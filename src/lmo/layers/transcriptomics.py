"""Transcriptomic layer.

1. GTEx v8 per-tissue age association.
   For every tissue with >= MIN_N post-mortem samples (cell lines excluded) we fit,
   per gene, OLS:  log2(TPM+1) ~ age + sex + Hardy scale (factor) + RIN + ischaemic time
   using open-access 10-year age brackets (midpoints). The matrix is streamed in
   chunks and every gene in a tissue shares one design, so the t statistic for age
   is computed in closed form from a QR decomposition. Genes are tested in a tissue
   only if median TPM >= 1 there.
   Gene summaries: Stouffer z across tissues (sqrt(n)-weighted), count of tissues
   with BH-FDR < 0.05 up / down.
   Caveat: Stouffer across tissues from the same donors is not independent, so the
   meta z is a ranking score, not a calibrated test.

2. Palmer et al. (2021) cross-species ageing transcriptome meta-signature (HAGR):
   signed -log10(q), positive = overexpressed with age.

3. CellAge senescence signature (Chatsirisupachai et al. 2021): signed by direction
   of change in senescent cells, magnitude -log10(p).
"""

import gzip

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from ..genes import map_ensembl, map_entrez, map_symbols, universe
from ..paths import PROC, RAW

MIN_N = 100
CHUNK = 2000
EXCLUDE = ("Cells - Cultured fibroblasts", "Cells - EBV-transformed lymphocytes")


def _design() -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    s = pd.read_csv(RAW / "gtex" / "sample_attributes.txt", sep="\t",
                    usecols=["SAMPID", "SMTSD", "SMAFRZE", "SMRIN", "SMTSISCH"])
    s = s[(s["SMAFRZE"] == "RNASEQ") & ~s["SMTSD"].isin(EXCLUDE)].dropna(subset=["SMRIN", "SMTSISCH"])
    s["SUBJID"] = s["SAMPID"].str.split("-").str[:2].str.join("-")
    p = pd.read_csv(RAW / "gtex" / "subject_phenotypes.txt", sep="\t")
    p["age"] = p["AGE"].str.split("-").str[0].astype(int) + 4.5
    s = s.merge(p[["SUBJID", "SEX", "DTHHRDY", "age"]], on="SUBJID").dropna(subset=["DTHHRDY"])
    s["DTHHRDY"] = s["DTHHRDY"].astype(int)
    tissues = s["SMTSD"].value_counts()
    tissues = tissues[tissues >= MIN_N].index
    designs = {}
    for t in tissues:
        st = s[s["SMTSD"] == t]
        X = pd.DataFrame({"intercept": 1.0, "age": st["age"].to_numpy(),
                          "rin": st["SMRIN"].to_numpy(), "isch": st["SMTSISCH"].to_numpy()}, index=st["SAMPID"])
        if st["SEX"].nunique() > 1:
            X["sex"] = (st["SEX"].to_numpy() == 2).astype(float)
        # Use the modal Hardy category as reference rather than lexicographically first.
        ref_level = str(st["DTHHRDY"].value_counts().index[0])
        hardy = pd.get_dummies(st["DTHHRDY"].astype(str), prefix="hardy", drop_first=False).astype(float)
        hardy = hardy.drop(columns=[f"hardy_{ref_level}"], errors="ignore")
        hardy = hardy.loc[:, hardy.sum() >= 5]
        X = pd.concat([X, hardy.set_axis(X.index)], axis=1)
        designs[t] = X
    return s, designs


def gtex_age_tstats() -> pd.DataFrame:
    """Return long table: gene_id, tissue, t, n, median_tpm."""
    _, designs = _design()
    path = RAW / "gtex" / "gene_tpm.gct.gz"
    with gzip.open(path, "rt") as fh:
        fh.readline(), fh.readline()
        header = fh.readline().rstrip("\n").split("\t")
    col_index = {c: i for i, c in enumerate(header)}
    prepared = {}
    for t, X in designs.items():
        keep = [c for c in X.index if c in col_index]
        Xk = X.loc[keep].to_numpy()
        # Drop rank-deficient columns (e.g. Hardy levels collinear in small tissues).
        ok = np.abs(np.diag(np.linalg.qr(Xk)[1])) > 1e-8
        Xk = Xk[:, ok]
        names = X.columns[ok]
        Q, R = np.linalg.qr(Xk)
        age_j = list(names).index("age")
        Rinv = np.linalg.inv(R)  # (X'X)^-1 = Rinv Rinv'
        xtx_inv_age = float((Rinv @ Rinv.T)[age_j, age_j])
        prepared[t] = {"idx": np.array([col_index[c] for c in keep]) - 2,  # minus Name, Description
                       "Q": Q, "Rinv": Rinv, "age_j": age_j, "xtx": xtx_inv_age,
                       "n": Xk.shape[0], "df": Xk.shape[0] - Xk.shape[1]}

    out = []
    reader = pd.read_csv(path, sep="\t", skiprows=2, chunksize=CHUNK, dtype={"Name": str, "Description": str})
    for k, chunk in enumerate(reader):
        ids = chunk["Name"].to_numpy()
        vals = chunk.iloc[:, 2:].to_numpy(dtype=np.float32)
        for t, p in prepared.items():
            Y = vals[:, p["idx"]].T  # samples x genes
            med = np.median(Y, axis=0)
            expressed = med >= 1.0
            if not expressed.any():
                continue
            Y = np.log2(Y[:, expressed].astype(np.float64) + 1.0)
            QtY = p["Q"].T @ Y
            beta = (p["Rinv"] @ QtY)[p["age_j"]]
            rss = (Y * Y).sum(0) - (QtY * QtY).sum(0)
            sigma2 = np.maximum(rss, 1e-12) / p["df"]
            tval = beta / np.sqrt(sigma2 * p["xtx"])
            out.append(pd.DataFrame({"gene_id": ids[expressed], "tissue": t, "beta_per_year": beta,
                                     "t": tval, "n": p["n"], "df": p["df"], "median_tpm": med[expressed]}))
        print(f"  chunk {k} done ({(k + 1) * CHUNK} genes)", flush=True)
    res = pd.concat(out, ignore_index=True)
    res["p"] = 2 * stats.t.sf(np.abs(res["t"]), res["df"])
    res["z"] = np.sign(res["t"]) * stats.norm.isf(np.clip(res["p"], 1e-300, 1) / 2)
    res["q"] = res.groupby("tissue")["p"].transform(lambda p: multipletests(p, method="fdr_bh")[1])
    return res


def summarise_gtex(res: pd.DataFrame) -> pd.DataFrame:
    res = res.assign(gene=map_ensembl(res["gene_id"])).dropna(subset=["gene"])
    n = res["n"] if "n" in res.columns else res["df"] + 1
    res = res.assign(n=n, w=np.sqrt(n))
    g = res.groupby("gene")
    meta = (g.apply(lambda d: (d["w"] * d["z"]).sum() / np.sqrt((d["w"] ** 2).sum()), include_groups=False)
            .rename("gtex_age_meta_z"))
    sig = res[res["q"] < 0.05]
    up = sig[sig["z"] > 0].groupby("gene").size().rename("gtex_n_tissues_up")
    down = sig[sig["z"] < 0].groupby("gene").size().rename("gtex_n_tissues_down")
    ntis = g.size().rename("gtex_n_tissues_expressed")
    out = pd.concat([meta, up, down, ntis], axis=1)
    out[["gtex_n_tissues_up", "gtex_n_tissues_down"]] = out[["gtex_n_tissues_up", "gtex_n_tissues_down"]].fillna(0)
    out["gtex_frac_tissues_age_assoc"] = (out["gtex_n_tissues_up"] + out["gtex_n_tissues_down"]) / out["gtex_n_tissues_expressed"]
    return out


def palmer_signature() -> pd.DataFrame:
    f = RAW / "hagr" / "uarrays_signatures_supplement" / "ageing_signatures.xlsx"
    parts = []
    for sheet, sign in (("TableS3-Over.All", 1), ("TableS7-Under.All", -1)):
        d = pd.read_excel(f, sheet_name=sheet, header=1)
        d["gene"] = map_entrez(d["Entrez"]).fillna(map_symbols(d["Gene"]))
        d["palmer_age_signed"] = sign * -np.log10(d["QValue"].clip(lower=1e-300))
        parts.append(d[["gene", "palmer_age_signed"]])
    d = pd.concat(parts, ignore_index=True).dropna(subset=["gene"])
    # A gene listed in both tables keeps the stronger signal.
    d = d.loc[d["palmer_age_signed"].abs().groupby(d["gene"]).idxmax()]
    return d.set_index("gene")


def cellage_signature() -> pd.DataFrame:
    d = pd.read_csv(RAW / "hagr" / "cells_cellSignatures" / "signatures1.csv", sep=";")
    d["gene"] = map_entrez(d["entrez_id"]).fillna(map_symbols(d["gene_symbol"]))
    sign = np.sign(d["ovevrexp"] - d["underexp"])
    d["senescence_signature_signed"] = sign * -np.log10(d["p_value"].clip(lower=1e-300))
    return d.dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")[["senescence_signature_signed"]]


def build(recompute_gtex: bool = False) -> pd.DataFrame:
    cache = PROC / "gtex_age_tstats.parquet"
    if recompute_gtex or not cache.exists():
        gtex_age_tstats().to_parquet(cache)
    res = pd.read_parquet(cache)
    out = pd.DataFrame(index=universe())
    out = out.join(summarise_gtex(res)).join(palmer_signature()).join(cellage_signature())
    return out
