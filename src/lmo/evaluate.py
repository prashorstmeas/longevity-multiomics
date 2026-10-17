"""Univariate association tests, external validation and pathway enrichment."""

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

from .genes import map_entrez
from .paths import RAW


def univariate(X: pd.DataFrame, y: pd.Series, contrast: str) -> pd.DataFrame:
    """Mann-Whitney U per feature; effect as AUROC (P(feature_case > feature_control))."""
    rows = []
    for c in X.columns:
        x = X.loc[y.index, c]
        ok = x.notna()
        a, b = x[ok & (y == 1)], x[ok & (y == 0)]
        if len(a) < 10 or len(b) < 10 or x[ok].nunique() < 2:
            continue
        u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        rows.append({"contrast": contrast, "feature": c, "n_case": len(a), "n_control": len(b),
                     "median_case": a.median(), "median_control": b.median(),
                     "auc_effect": u / (len(a) * len(b)), "p": p})
    d = pd.DataFrame(rows)
    d["q"] = multipletests(d["p"], method="fdr_bh")[1]
    return d.sort_values("p")


def external_validation(score: pd.Series, labelled: set[str], sets: dict[str, set[str]]) -> pd.DataFrame:
    """AUROC of the score for held-out evidence sets, among genes NOT used as positives."""
    pool = score.index.difference(pd.Index(sorted(labelled)))
    s = score.loc[pool]
    rows = []
    for name, genes in sets.items():
        y = s.index.isin(genes).astype(int)
        if y.sum() < 5:
            continue
        auc = roc_auc_score(y, s)
        # Mann-Whitney p for AUROC != 0.5
        p = stats.mannwhitneyu(s[y == 1], s[y == 0], alternative="greater").pvalue
        top = s.rank(ascending=False) <= 500
        rows.append({"set": name, "n_heldout_in_pool": int(y.sum()), "pool": len(s), "auroc": auc,
                     "p_one_sided": p, "hits_in_top500": int((top & (y == 1)).sum()),
                     "expected_in_top500": 500 * y.mean()})
    return pd.DataFrame(rows)


def reactome_sets(universe: pd.Index, min_size: int = 10, max_size: int = 500) -> dict[str, tuple[str, set[str]]]:
    r = pd.read_csv(RAW / "reactome" / "NCBI2Reactome.txt", sep="\t", header=None, dtype=str,
                    names=["entrez", "pathway", "url", "name", "evidence", "species"])
    r = r[r["species"] == "Homo sapiens"]
    r["gene"] = map_entrez(r["entrez"])
    r = r.dropna(subset=["gene"])
    r = r[r["gene"].isin(universe)]
    out = {}
    for (pid, name), g in r.groupby(["pathway", "name"]):
        genes = set(g["gene"])
        if min_size <= len(genes) <= max_size:
            out[pid] = (name, genes)
    return out


def enrich(hits: set[str], universe: pd.Index, sets: dict[str, tuple[str, set[str]]]) -> pd.DataFrame:
    N, n = len(universe), len(hits)
    rows = []
    for pid, (name, genes) in sets.items():
        k = len(hits & genes)
        if k < 3:
            continue
        K = len(genes)
        p = stats.hypergeom.sf(k - 1, N, K, n)
        rows.append({"pathway": pid, "name": name, "overlap": k, "set_size": K,
                     "fold": (k / n) / (K / N), "p": p, "genes": ",".join(sorted(hits & genes))})
    d = pd.DataFrame(rows)
    if d.empty:
        return d
    d["q"] = multipletests(d["p"], method="fdr_bh")[1]
    return d.sort_values("p")


def bootstrap_auc(y: np.ndarray, s: np.ndarray, n: int = 1000, seed: int = 1) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    aucs = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() == y[i].max():
            continue
        aucs.append(roc_auc_score(y[i], s[i]))
    return tuple(np.percentile(aucs, [2.5, 97.5]))


EV_LAYERS = ["ev_genomics", "ev_transcriptomics", "ev_epigenomics", "ev_proteomics"]


def leave_one_layer_out_topk(scores: pd.DataFrame, pool: pd.Index, k: int = 100) -> pd.Series:
    """How many leave-one-evidence-layer-out rankings keep each pool gene in the top k.

    Each variant drops one human evidence layer from the label-free mean, re-ranks it
    genome-wide, and recombines it with the model-score percentile exactly as the main
    convergence score does. Returns counts in 0..len(EV_LAYERS) for the pool genes.
    """
    hits = pd.Series(0, index=pool)
    for layer in EV_LAYERS:
        others = [c for c in EV_LAYERS if c != layer]
        lf = scores[others].mean(axis=1, skipna=True).fillna(0).rank(pct=True)
        conv = np.sqrt(scores["pct_longevity"] * lf).loc[pool]
        hits.loc[conv.nlargest(k).index] += 1
    return hits
