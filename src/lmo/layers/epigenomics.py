"""Epigenomic layer: genes harbouring CpGs selected by DNA-methylation clocks.

CpGs are assigned to genes with the Zhou-lab InfiniumAnnotation (GENCODE v36,
hg38) for HM450 and EPIC. Clock groups:

  chronological  Horvath (pan-tissue), Horvath skin & blood, Hannum, Lin, Zhang (10 CpG)
  mortality      PhenoAge, DunedinPACE, GrimAge v2 (CpGs of all DNAm protein surrogates)
  causal         Ying et al. 2024 CausAge (epigenome-wide MR-selected CpGs)
  damage/adapt   Ying DamAge (CpGs whose methylation changes are causally damaging) and
                 AdaptAge (protective / adaptive) - a directional signal.

Clock membership is sparse by design (penalised regression picks one CpG from a
correlated block), so absence is weak evidence of absence.

Age EWAS (EWAS Catalog): marginal CpG-age associations from the adult
chronological-age EWAS in the Catalog (childhood and fetal analyses excluded),
p < EWAS_P. Unlike the clocks this is not sparse, so it captures whole
age-differentially-methylated regions. Gene features: number of significant CpGs,
number of studies, and the fraction hypermethylated with age.
"""

import numpy as np
import pandas as pd

from ..genes import map_symbols, universe
from ..paths import RAW

GROUPS = {
    "chrono": ["Horvath1", "Horvath2", "Hannum", "Lin", "Zhang_10"],
    "mortality": ["PhenoAge", "DunedinPACE", "GrimAgeV2"],
    "causal": ["YingCausAge"],
    "damage": ["YingDamAge"],
    "adapt": ["YingAdaptAge"],
}


def cpg_to_gene() -> pd.DataFrame:
    parts = []
    for f in ("HM450.hg38.manifest.gencode.v36.tsv.gz", "EPIC.hg38.manifest.gencode.v36.tsv.gz"):
        a = pd.read_csv(RAW / "epi" / f, sep="\t", usecols=["probeID", "genesUniq"]).dropna()
        parts.append(a)
    a = pd.concat(parts).drop_duplicates("probeID")
    a = a.assign(raw=a["genesUniq"].str.split(";")).explode("raw")
    a["gene"] = map_symbols(a["raw"])
    return a.dropna(subset=["gene"])[["probeID", "gene"]].drop_duplicates()


def clock_cpgs(name: str) -> set[str]:
    d = pd.read_csv(RAW / "epi" / f"clock_{name}.csv", encoding="utf-8-sig")
    col = "var" if name.startswith("GrimAge") else "CpGmarker"
    return {c for c in d[col].astype(str) if c.startswith(("cg", "ch"))}


EWAS_P = 1e-7
EWAS_EXCLUDE = r"Mulder|age_4_vs_age_0|fetal"
EWAS_CHILD_AGE = r"Children|Infants|Newborns|Fetal|Prenatal"


def ewas_age_studies() -> pd.DataFrame:
    s = pd.read_csv(RAW / "ewas" / "ewascatalog-studies.txt.gz", sep="\t", dtype=str)
    is_age = s["trait"].str.fullmatch(r"(?i)(chronological )?age") | s["efo"].fillna("").str.fullmatch("EFO_0000246")
    is_child = s["study_id"].str.contains(EWAS_EXCLUDE, case=False, na=False) | s["age"].fillna("").str.contains(
        EWAS_CHILD_AGE, case=False
    )
    return s[is_age & ~is_child]


def ewas_age(a: pd.DataFrame) -> pd.DataFrame:
    ids = set(ewas_age_studies()["study_id"])
    parts = []
    for chunk in pd.read_csv(RAW / "ewas" / "ewascatalog-results.txt.gz", sep="\t", chunksize=1_000_000,
                             usecols=[0, 1, 3, 5], names=["cpg", "beta", "p", "study_id"], header=0,
                             low_memory=False):
        chunk = chunk[chunk["study_id"].isin(ids)]
        chunk = chunk[pd.to_numeric(chunk["p"], errors="coerce") < EWAS_P]
        parts.append(chunk)
    r = pd.concat(parts)
    r = r.merge(a, left_on="cpg", right_on="probeID")
    beta = pd.to_numeric(r["beta"], errors="coerce")
    # Preserve NaN when beta is missing ("-" in Reynolds et al. monocytes/T cells) rather than
    # coercing NaN > 0 to False (hypomethylated).
    r["hyper"] = np.where(beta.isna(), np.nan, (beta > 0).astype(float))
    g = r.groupby("gene")
    per_cpg = r.drop_duplicates(["gene", "cpg"])
    return pd.DataFrame({
        "epi_ewas_age_n_cpgs": per_cpg.groupby("gene")["cpg"].nunique(),
        "epi_ewas_age_n_studies": g["study_id"].nunique(),
        "epi_ewas_age_frac_hyper": g["hyper"].mean(),
    })


def build() -> pd.DataFrame:
    a = cpg_to_gene()
    out = pd.DataFrame(index=universe())
    for group, clocks in GROUPS.items():
        cpgs = set().union(*(clock_cpgs(c) for c in clocks))
        out[f"epi_{group}_n_cpgs"] = a[a["probeID"].isin(cpgs)].groupby("gene")["probeID"].nunique()
    out = out.fillna(0)
    out["epi_damage_minus_adapt"] = out["epi_damage_n_cpgs"] - out["epi_adapt_n_cpgs"]
    # Number of 450K/EPIC probes on the gene: an exposure term, since longer genes
    # with more probes are more likely to contain any clock CpG.
    out["epi_n_probes_on_gene"] = a.groupby("gene")["probeID"].nunique().reindex(out.index).fillna(0)
    ew = ewas_age(a)
    out = out.join(ew)
    out[["epi_ewas_age_n_cpgs", "epi_ewas_age_n_studies"]] = out[["epi_ewas_age_n_cpgs",
                                                                  "epi_ewas_age_n_studies"]].fillna(0)
    return out
