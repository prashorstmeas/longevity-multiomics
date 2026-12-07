"""GenAge label-curation audit against published C. elegans RNAi lifespan screens.

Input: data/curation/<source_id>.csv (one file per screen; schema in scripts/curation/SCHEMA.md),
one row per RNAi clone per trial/panel, transcribed from the supplementary tables of
  Murphy et al. 2003 (Nature)        - DAF-16 targets, Table 2s
  Hansen et al. 2005 (PLoS Genet)    - genome-wide screen, Tables S1-S2
  Curran & Ruvkun 2007 (PLoS Genet)  - essential genes, Table 1 / Table S2
  Sinha & Rae 2014 (PLoS One)        - germline-less longevity, Tables S8-S10
Each row keeps the verbatim source text so every value can be traced.

Questions:
  1. Which genes with a significant RNAi lifespan effect are missing from GenAge?
  2. Which human genes would gain a label (and so are not really "novel")?
  3. Treating those uncurated positives as a hold-out set: does the existing
     out-of-fold model rank them highly, and do its direction calls agree?

Direction convention (GenAge): RNAi shortens lifespan -> pro-longevity;
RNAi extends lifespan -> anti-longevity.
"""

from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

from .evaluate import bootstrap_auc
from .labels import orthology
from .paths import RAW, ROOT

CURATION = ROOT / "data" / "curation"  # one <source_id>.csv per screen; schema in scripts/curation/SCHEMA.md
SOURCES = ["murphy2003", "hansen2005", "curran2007", "sinha2014"]
# Genes used as positive/negative controls in these screens; already in GenAge.
CONTROLS = {"daf-2", "daf-16", "age-1", "eri-1", "vector", "l4440", "control"}
# WormBase renames whose old GenAge symbol/discontinued Entrez ID is absent from NCBI Synonyms.
WORM_RENAMED = {"dic-1": "ints-6"}


def load_screens() -> pd.DataFrame:
    """Concatenate the per-source extraction tables (missing sources are reported, not fatal)."""
    parts, missing = [], []
    for src in SOURCES:
        f = CURATION / f"{src}.csv"
        if f.exists():
            parts.append(pd.read_csv(f, dtype={"significant_p05": str, "combined_rnai": str,
                                               "sequence_name": str, "gene_name_as_printed": str}))
        else:
            missing.append(src)
    if missing:
        print("missing curation tables:", missing)
    rows = pd.concat(parts, ignore_index=True)
    rows["p_value"] = pd.to_numeric(rows["p_value"], errors="coerce")
    return rows


@lru_cache(maxsize=1)
def worm_gene_table() -> pd.DataFrame:
    g = pd.read_csv(RAW / "worm" / "Caenorhabditis_elegans.gene_info.gz", sep="\t",
                    usecols=["GeneID", "Symbol", "LocusTag", "Synonyms", "dbXrefs"], dtype=str)
    g["wbgene"] = g["dbXrefs"].str.extract(r"WormBase:(WBGene\d+)")
    g["seq"] = g["LocusTag"].str.replace("^CELE_", "", regex=True)
    return g.dropna(subset=["wbgene"]).reset_index(drop=True)


def _lookup(g: pd.DataFrame) -> dict[str, tuple[str, str]]:
    """Lower-cased symbol / sequence name / synonym -> (wbgene, symbol); primary symbols win."""
    primary: dict[str, set[tuple[str, str]]] = {}
    synonyms: dict[str, set[tuple[str, str]]] = {}
    for wb, sym, seq, syn in g[["wbgene", "Symbol", "seq", "Synonyms"]].itertuples(index=False):
        for n in (sym, seq):
            if isinstance(n, str) and n and n != "-":
                primary.setdefault(n.lower(), set()).add((wb, sym))
        if isinstance(syn, str) and syn != "-":
            for n in syn.split("|"):
                if n and n != "-":
                    synonyms.setdefault(n.lower(), set()).add((wb, sym))
    out = {k: next(iter(v)) for k, v in synonyms.items() if len(v) == 1}
    out.update({k: next(iter(v)) for k, v in primary.items() if len(v) == 1})
    return out


def resolve_worm_entry(symbol: str | float, entrez: str | float | None = None) -> tuple[str | float, str | float]:
    """Resolve a C. elegans symbol/sequence name (with Entrez fallback) to (wbgene, current_symbol).

    Symbol / sequence-name lookup runs before Entrez ID so stale/reassigned NCBI GeneIDs
    (e.g. nuo-3, ZC132.3 in GenAge) cannot override an exact symbol match.
    """
    lk = _lookup_cached()
    by_entrez = _entrez_lookup_cached()
    if isinstance(symbol, str) and symbol.strip():
        raw = symbol.strip().lower()
        norm = raw.removeprefix("cele_")
        norm = WORM_RENAMED.get(norm, norm)
        cands = [norm]
        if "." in norm and norm[-1].isalpha():
            cands.append(norm[:-1])
        first_tok = norm.split()[0]
        if first_tok != norm:
            cands.append(WORM_RENAMED.get(first_tok, first_tok))
        for k in cands:
            if k in lk:
                return lk[k]
    if entrez is not None and not pd.isna(entrez):
        eid = str(entrez).strip().removesuffix(".0")
        if eid in by_entrez:
            return by_entrez[eid]
    return (np.nan, np.nan)


@lru_cache(maxsize=1)
def _lookup_cached() -> dict[str, tuple[str, str]]:
    return _lookup(worm_gene_table())


@lru_cache(maxsize=1)
def _entrez_lookup_cached() -> dict[str, tuple[str, str]]:
    g = worm_gene_table()
    return dict(zip(g["GeneID"], zip(g["wbgene"], g["Symbol"])))


def resolve(rows: pd.DataFrame) -> pd.DataFrame:
    """Attach WormBase gene IDs. Sequence names win; isoform suffixes and descriptions are handled."""
    lk = _lookup_cached()

    def one(seq, name):
        for cand in (seq, name):
            if not isinstance(cand, str) or not cand.strip():
                continue
            c = cand.strip().lower().removeprefix("cele_")
            c = WORM_RENAMED.get(c, c)
            tries = [c]
            if "." in c and c[-1].isalpha():
                tries.append(c[:-1])
            first_tok = c.split()[0]
            if first_tok != c:
                tries.append(WORM_RENAMED.get(first_tok, first_tok))
            for k in tries:
                if k in lk:
                    return lk[k]
        return (np.nan, np.nan)

    res = [one(s, n) for s, n in zip(rows["sequence_name"], rows["gene_name_as_printed"])]
    return rows.assign(wbgene=[r[0] for r in res], worm_symbol=[r[1] for r in res])


def genage_worm() -> pd.DataFrame:
    m = pd.read_csv(RAW / "hagr" / "genes_models_genes" / "genage_models.csv")
    m = m[m["organism"] == "Caenorhabditis elegans"]
    res = [resolve_worm_entry(s, e) for s, e in zip(m["symbol"], m["entrez gene id"])]
    return m.assign(wbgene=[r[0] for r in res], resolved_symbol=[r[1] for r in res])[
        ["wbgene", "symbol", "resolved_symbol", "longevity influence", "lifespan effect"]]


def worm_gene_summary(rows: pd.DataFrame) -> pd.DataFrame:
    """One row per worm gene: significant effects, evidence strength and GenAge status."""
    # Rows the authors flag as sick animals ("appeared unhealthy", Hansen 2005 '#') report
    # sickness, not ageing, so they do not count towards a direction call.
    sick = rows.get("notes", pd.Series("", index=rows.index)).fillna("").str.contains("unhealthy", case=False)
    rows = rows[(rows["combined_rnai"].astype(str) != "1") & ~sick
                & ~rows["worm_symbol"].str.lower().isin(CONTROLS)].dropna(subset=["wbgene"])
    sig = rows[rows["significant_p05"].astype(str) == "1"]
    agg = rows.groupby("wbgene").agg(
        worm_symbol=("worm_symbol", "first"),
        n_tests=("source_id", "size"),
        sources=("source_id", lambda s: ",".join(sorted(set(s)))),
    )
    sig_sources = sig.groupby("wbgene")["source_id"].agg(lambda s: ",".join(sorted(set(s))))
    agg["sources"] = sig_sources.reindex(agg.index).fillna(agg["sources"])
    agg["n_sig_shorten"] = sig[sig["effect"] == "shorten"].groupby("wbgene").size()
    agg["n_sig_extend"] = sig[sig["effect"] == "extend"].groupby("wbgene").size()
    agg["min_p"] = rows.groupby("wbgene")["p_value"].min()
    if "strain_background" in rows.columns:
        is_mutant_bg = sig["strain_background"].fillna("").str.contains(r"daf-2|glp-1", case=False)
        agg["wildtype_sig"] = (~is_mutant_bg).groupby(sig["wbgene"]).any().reindex(agg.index, fill_value=False)
    agg[["n_sig_shorten", "n_sig_extend"]] = agg[["n_sig_shorten", "n_sig_extend"]].fillna(0).astype(int)
    agg["audit_direction"] = np.select(
        [(agg["n_sig_shorten"] > 0) & (agg["n_sig_extend"] == 0),
         (agg["n_sig_extend"] > 0) & (agg["n_sig_shorten"] == 0),
         (agg["n_sig_extend"] > 0) & (agg["n_sig_shorten"] > 0)],
        ["pro", "anti", "conflict"], "ns")
    # Strong: significant in >= 2 trials/panels, or a single test at p <= 0.001.
    n_sig = agg["n_sig_shorten"] + agg["n_sig_extend"]
    agg["evidence"] = np.select([n_sig >= 2, (n_sig == 1) & (agg["min_p"] <= 0.001), n_sig == 1],
                                ["strong", "strong", "weak"], "none")
    ga = genage_worm().dropna(subset=["wbgene"]).drop_duplicates("wbgene").set_index("wbgene")
    agg = agg.join(ga[["longevity influence"]].rename(columns={"longevity influence": "genage_influence"}))
    agg["in_genage"] = agg["genage_influence"].notna()
    return agg


def human_impact(worm: pd.DataFrame, labels: pd.DataFrame) -> pd.DataFrame:
    """Map uncurated significant worm genes to human orthologues (same filter as labels.py)."""
    o = orthology()
    o = o[o["species"] == "worm"]
    g = worm_gene_table()
    wb_by_sym = dict(zip(g["Symbol"].str.lower(), g["wbgene"]))
    o = o.assign(wbgene=o["model_symbol"].str.lower().map(wb_by_sym)).dropna(subset=["wbgene"])
    miss = worm[(worm["audit_direction"].isin(["pro", "anti"])) & ~worm["in_genage"]]
    j = miss.reset_index().merge(o[["wbgene", "human", "n_algos"]], on="wbgene")
    j = j.join(labels[["label_any", "direction", "conserved"]], on="human")
    return j.rename(columns={"direction": "current_label_direction"})


def holdout_validation(hum: pd.DataFrame, scores: pd.DataFrame) -> dict:
    """Score uncurated positives with the existing out-of-fold model (they were never labels)."""
    new = hum[hum["label_any"] == 0]
    pos = set(new["human"])
    pool = scores[(scores["label_any"] == 0) & (scores["conserved"] == 1)]
    y = pool.index.isin(pos).astype(int)
    out = {"n_new_positive_human_genes": int(y.sum())}
    if y.sum() >= 5:
        s = pool["p_longevity"].to_numpy()
        out["auroc_p_longevity"] = roc_auc_score(y, s)
        out["auroc_ci95"] = bootstrap_auc(y, s, n=1000)
        out["mannwhitney_p_greater"] = stats.mannwhitneyu(s[y == 1], s[y == 0], alternative="greater").pvalue
        lf = pool["label_free_score"].fillna(0).to_numpy()
        out["auroc_label_free"] = roc_auc_score(y, lf)
        top = pool["p_longevity"].rank(ascending=False) <= 500
        out["hits_in_top500"] = int((top & (y == 1)).sum())
        out["expected_in_top500"] = 500 * y.mean()
    # Direction: unambiguous new genes only (all worm evidence agrees for that human gene).
    d = new.groupby("human")["audit_direction"].agg(lambda s: s.iloc[0] if s.nunique() == 1 else "conflict")
    d = d[d.isin(["pro", "anti"])]
    if d.nunique() == 2 and len(d) >= 10:
        yd = (d == "pro").astype(int).to_numpy()
        sd = scores.loc[d.index, "p_pro"].to_numpy()
        out["direction_n"] = len(d)
        out["direction_n_pro"] = int(yd.sum())
        out["direction_auroc_p_pro"] = roc_auc_score(yd, sd)
        out["direction_auroc_ci95"] = bootstrap_auc(yd, sd, n=1000, stratified=True)
    return out


def genage_agreement(worm: pd.DataFrame) -> pd.DataFrame:
    """Sanity check of the extraction: direction agreement where the gene IS in GenAge."""
    w = worm[worm["in_genage"] & worm["audit_direction"].isin(["pro", "anti"])]
    exp = w["genage_influence"].map({"Pro-Longevity": "pro", "Anti-Longevity": "anti"})
    return pd.crosstab(w["audit_direction"], exp.fillna("other"), rownames=["audit"], colnames=["genage"])

