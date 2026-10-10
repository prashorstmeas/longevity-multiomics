"""Functional-genomic layers.

constraint  gnomAD v4.1 LoF/missense constraint for the MANE Select (else canonical)
            transcript: LOEUF, pLI, missense z.
curated     (sensitivity analysis only - not in the primary model)
            CellAge senescence inducers (+1) / inhibitors (-1) and LongevityMap
            significant human candidate-gene associations. Both rest on
            hypothesis-driven studies whose gene choice was often informed by
            model-organism results, so they can leak label information.
"""

import pandas as pd

from ..genes import map_entrez, map_symbols, universe
from ..paths import RAW


def constraint() -> pd.DataFrame:
    g = pd.read_csv(RAW / "gnomad" / "gnomad.v4.1.constraint_metrics.tsv", sep="\t",
                    usecols=["gene", "transcript", "canonical", "mane_select", "lof.oe_ci.upper",
                             "lof.pLI", "mis.z_score"], low_memory=False)
    g = g[g["transcript"].str.startswith(("ENST", "NM_"))]
    g["rank"] = (g["mane_select"].astype(str) == "true") * 2 + (g["canonical"].astype(str) == "true")
    g = g.sort_values("rank", ascending=False).dropna(subset=["lof.oe_ci.upper"])
    g["sym"] = map_symbols(g["gene"])
    g = g.dropna(subset=["sym"]).drop_duplicates("sym").set_index("sym")
    return g.rename(columns={"lof.oe_ci.upper": "constraint_loeuf", "lof.pLI": "constraint_pli",
                             "mis.z_score": "constraint_mis_z"})[
        ["constraint_loeuf", "constraint_pli", "constraint_mis_z"]]


def curated() -> pd.DataFrame:
    c = pd.read_csv(RAW / "hagr" / "cells_cellAge" / "cellage3.tsv", sep="\t")
    c["gene"] = map_entrez(c["Entrez ID"]).fillna(map_symbols(c["Gene symbol"]))
    eff = c["Senescence Effect"].map({"Induces": 1, "Inhibits": -1}).fillna(0)
    cell = eff.groupby(c["gene"]).mean().rename("cur_cellage_effect")
    lm = pd.read_csv(RAW / "hagr" / "longevity_longevity_genes" / "longevity.csv")
    lm = lm.assign(raw=lm["Gene(s)"].astype(str).str.split(",")).explode("raw")
    lm["gene"] = map_symbols(lm["raw"])
    sig = lm[lm["Association"] == "significant"].groupby("gene")["PubMed"].nunique().rename("cur_longevitymap_sig")
    out = pd.DataFrame(index=universe()).join(cell).join(sig)
    return out.fillna(0)


def build() -> pd.DataFrame:
    return pd.DataFrame(index=universe()).join(constraint())
