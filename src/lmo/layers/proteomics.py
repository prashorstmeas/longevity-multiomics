"""Plasma proteomic layer.

Lehallier et al. 2019 (Nat Med): 2,925 SomaScan aptamers in 4,263 people aged
18-95, linear model protein ~ age + sex + cohort (ST4). Single-gene aptamers
are converted to signed z scores (positive = rises with age) and duplicate
aptamers for the same gene are averaged (equal-weight mean z, avoiding
min-p winner's curse and cancelling opposite-sign discordant probes).

Argentieri et al. 2024 (Nat Med): 204 Olink proteins selected by the UK Biobank
ProtAge clock (TS1) - membership indicator.
"""

import numpy as np
import pandas as pd
from scipy import stats

from ..genes import map_entrez, map_symbols, map_uniprot, universe
from ..paths import RAW

PROTAGE_ALIASES = {"NTproBNP": "NPPB", "NT-proBNP": "NPPB"}


def lehallier() -> pd.DataFrame:
    f = RAW / "prot" / "lehallier2019_MOESM3.xlsx"
    nom = pd.read_excel(f, sheet_name="ST1 Nomenclature 2,925 proteins", header=2)
    res = pd.read_excel(f, sheet_name="ST4 Linear modeling - Human", header=2)
    d = res.merge(nom[["ID", "EntrezGeneID", "EntrezGeneSymbol", "UniProt"]], on="ID", how="left")
    # Multi-target aptamers (complexes) list several genes/UniProt accessions; keep single-gene only.
    multi = (d["EntrezGeneID"].fillna("").astype(str).str.contains(r"[ ,;|]")
             | d["UniProt"].fillna("").astype(str).str.contains(r"[ ,;|]"))
    d = d[~multi].copy()
    d["gene"] = (map_entrez(d["EntrezGeneID"])
                 .fillna(map_symbols(d["EntrezGeneSymbol"]))
                 .fillna(map_uniprot(d["UniProt"])))
    d = d.dropna(subset=["gene"])
    p = d["p.Age"].astype(float).clip(lower=1e-300)
    d["prot_age_z"] = np.sign(d["Coefficient.Age"]) * stats.norm.isf(p / 2)
    return d.groupby("gene")[["prot_age_z"]].mean()


def protage() -> pd.Series:
    a = pd.read_excel(RAW / "prot" / "argentieri2024_MOESM3.xlsx", sheet_name="TS1. ProtAge APs")
    g = (map_uniprot(a["UniProt ID"])
         .fillna(map_symbols(a["Gene_name"]))
         .fillna(a["Gene_name"].map(PROTAGE_ALIASES)))
    return pd.Series(1, index=pd.Index(g.dropna().unique()), name="prot_protage_member")


def build() -> pd.DataFrame:
    out = pd.DataFrame(index=universe()).join(lehallier())
    out["prot_measured"] = out["prot_age_z"].notna().astype(int)
    out = out.join(protage())
    out["prot_protage_member"] = out["prot_protage_member"].fillna(0)
    return out
