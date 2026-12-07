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
    if d.empty:
        return d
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
        # One-sided Mann-Whitney p for AUROC > 0.5
        p = stats.mannwhitneyu(s[y == 1], s[y == 0], alternative="greater").pvalue
        top = s.rank(ascending=False, method="min") <= 500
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


def enrich(hits: set[str], universe: pd.Index, sets: dict[str, tuple[str, set[str]]],
           min_overlap: int = 3, restrict_to_annotated: bool = True) -> pd.DataFrame:
    """Hypergeometric pathway enrichment with BH-FDR across ALL tested pathways.

    When restrict_to_annotated is True (default), both background and hits are restricted to
    genes annotated in at least one pathway in `sets`, avoiding inflation from annotation-rate
    differences between candidate lists and the genome. BH-FDR is always computed across every
    non-empty pathway *before* filtering display rows to overlap >= min_overlap.
    """
    u_set = set(universe)
    if restrict_to_annotated and sets:
        u_set &= set().union(*(g for _, g in sets.values()))
    h_u = set(hits) & u_set
    N, n = len(u_set), len(h_u)
    if N == 0 or n == 0:
        return pd.DataFrame()
    rows = []
    for pid, (name, genes) in sets.items():
        g_u = genes & u_set
        K = len(g_u)
        if K == 0:
            continue
        ov = h_u & g_u
        k = len(ov)
        p = 1.0 if k == 0 else float(stats.hypergeom.sf(k - 1, N, K, n))
        rows.append({"pathway": pid, "name": name, "overlap": k, "set_size": K, "background_n": N,
                     "fold": (k / n) / (K / N), "p": p, "genes": ",".join(sorted(ov))})
    d = pd.DataFrame(rows)
    if d.empty:
        return d
    d["q"] = multipletests(d["p"], method="fdr_bh")[1]
    return d[d["overlap"] >= min_overlap].sort_values("p")


def bootstrap_auc(y: np.ndarray, s: np.ndarray, n: int = 1000, seed: int = 1,
                  groups: np.ndarray | None = None, stratified: bool = False) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    aucs = []
    if groups is not None:
        uniq = np.unique(groups)
        idx_by_g = [np.flatnonzero(groups == g) for g in uniq]
        for _ in range(n):
            drawn = rng.integers(0, len(idx_by_g), len(idx_by_g))
            i = np.concatenate([idx_by_g[j] for j in drawn])
            if y[i].min() == y[i].max():
                continue
            aucs.append(roc_auc_score(y[i], s[i]))
    elif stratified:
        pos = np.flatnonzero(y == 1)
        neg = np.flatnonzero(y == 0)
        for _ in range(n):
            i = np.r_[rng.choice(pos, len(pos), replace=True), rng.choice(neg, len(neg), replace=True)]
            aucs.append(roc_auc_score(y[i], s[i]))
    else:
        for _ in range(n):
            i = rng.integers(0, len(y), len(y))
            if y[i].min() == y[i].max():
                continue
            aucs.append(roc_auc_score(y[i], s[i]))
    return tuple(np.percentile(aucs, [2.5, 97.5]))


EV_LAYERS = ["ev_genomics", "ev_transcriptomics", "ev_epigenomics", "ev_proteomics"]


def leave_one_layer_out_topk(scores: pd.DataFrame, pool: pd.Index, k: int = 100) -> pd.Series:
    """How many leave-one-evidence-layer-out rankings keep each pool gene in the top k.

    Each variant drops one human evidence layer from the label-free mean (filling unmeasured
    proteomics as 0.0 to match integrate.label_free_score), re-ranks it genome-wide, and
    recombines it with the model-score percentile. Returns counts in 0..len(EV_LAYERS).
    """
    hits = pd.Series(0, index=pool)
    for layer in EV_LAYERS:
        others = [c for c in EV_LAYERS if c != layer]
        lf = scores[others].fillna(0.0).mean(axis=1).rank(pct=True)
        conv = np.sqrt(scores["pct_longevity"] * lf).loc[pool]
        hits.loc[conv.nlargest(k).index] += 1
    return hits
