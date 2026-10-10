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
"""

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
    return out
