"""Human genetic layer from the NHGRI-EBI GWAS Catalog.

Two trait families, both scored per gene as the strongest association
(-log10 p, capped at 50) among SNPs the Catalog maps to that gene
(MAPPED_GENE, which includes flanking genes for intergenic hits), plus the number
of distinct studies:

  longevity  - longevity / exceptional longevity, (parental) lifespan, age at death,
               healthspan, survival to old age
  ageing     - human ageing biomarkers: epigenetic age acceleration, frailty,
               telomere length, biological / phenotypic age, facial ageing

Disease-specific "survival" traits (e.g. survival in cancer) are excluded.
GWAS mapped genes are positional, not causal, so this layer carries locus-level noise.
"""

import io
import re
import zipfile

import numpy as np
import pandas as pd

from ..genes import map_symbols, universe
from ..paths import RAW

LONGEVITY = re.compile(
    r"longevity|life ?span|age at death|healthspan|parental.*(?:lifespan|age at death|attained age)|"
    r"survival to (?:age|old)|centenarian|attained age", re.IGNORECASE)
AGEING = re.compile(
    r"epigenetic age|(?:dna ?m|intrinsic|extrinsic|grimage|phenoage|hannum|horvath).*accelerat|"
    r"age acceleration|frailty|telomere length|biological age|phenotypic age|facial aging|facial ageing|"
    r"perceived age|aging rate|ageing rate|pace of aging", re.IGNORECASE)
EXCLUDE = re.compile(r"cancer|tumou?r|carcinoma|leukemia|lymphoma|transplant|sepsis|covid|hiv|graft|"
                     r"progression-free|cirrhosis|heart failure|stroke|melanoma|glioma|myeloma|"
                     r"reproductive|accelerometer|physical activity|alcohol use disorder", re.IGNORECASE)


def load_catalog() -> pd.DataFrame:
    cols = ["DISEASE/TRAIT", "MAPPED_TRAIT", "MAPPED_GENE", "P-VALUE", "STUDY ACCESSION", "SNPS"]
    with zipfile.ZipFile(RAW / "gwas" / "gwas_catalog_associations.zip") as z:
        # The export is split into one TSV per publication year.
        df = pd.concat([pd.read_csv(io.BytesIO(z.read(n)), sep="\t", dtype=str, usecols=cols)
                        for n in z.namelist() if n.endswith(".tsv")], ignore_index=True)
    df["P-VALUE"] = pd.to_numeric(df["P-VALUE"], errors="coerce")
    return df


def _explode_genes(df: pd.DataFrame) -> pd.DataFrame:
    g = df["MAPPED_GENE"].fillna("").str.split(r"\s*(?:,|;| - | x )\s*", regex=True)
    df = df.assign(raw_gene=g).explode("raw_gene")
    df = df[df["raw_gene"].str.len() > 0]
    df = df.assign(gene=map_symbols(df["raw_gene"]))
    return df.dropna(subset=["gene"])


def select_associations(df: pd.DataFrame) -> pd.DataFrame:
    """Filter GWAS Catalog rows to genome-wide significant longevity/ageing traits."""
    trait = df["DISEASE/TRAIT"].fillna("") + " | " + df["MAPPED_TRAIT"].fillna("")
    fam = pd.Series(pd.NA, index=df.index, dtype="object")
    fam[trait.str.contains(AGEING.pattern, flags=re.IGNORECASE, regex=True)] = "ageing"
    fam[trait.str.contains(LONGEVITY.pattern, flags=re.IGNORECASE, regex=True)] = "longevity"
    excl = trait.str.contains(EXCLUDE.pattern, flags=re.IGNORECASE, regex=True) & ~trait.str.contains(
        r"^[^|]*(?:longevity|parental lifespan)", case=False, regex=True
    )
    fam[excl] = pd.NA
    sel = df.assign(family=fam).dropna(subset=["family", "P-VALUE"])
    return sel[sel["P-VALUE"] <= 5e-8]


def gene_weighted_loci(sel: pd.DataFrame) -> pd.DataFrame:
    """One row per (association/locus, gene) with a gene weight in [0, 1].

    Studies with genome-wide significant Open Targets credible sets use L2G scores
    as weights (fine-mapped loci). Studies without them fall back to positional
    MAPPED_GENE with the weight split evenly across the genes mapped to that SNP.
    """
    from . import opentargets

    rows = []
    for fam in ("longevity", "ageing"):
        fs = sel[sel["family"] == fam]
        ids = sorted(fs["STUDY ACCESSION"].unique())
        t = opentargets.l2g_table(ids)
        t = t[(t["p"] <= 5e-8) & (t["l2g"] >= 0.05)]
        covered = set(t["study"])
        rows.append(pd.DataFrame({"family": fam, "study": t["study"], "locus": t["locus"], "gene": t["gene"],
                                  "weight": t["l2g"], "p": t["p"], "source": "l2g"}))
        pos = _explode_genes(fs[~fs["STUDY ACCESSION"].isin(covered)].reset_index(names="assoc"))
        n_genes = pos.groupby("assoc")["gene"].transform("nunique")
        rows.append(pd.DataFrame({"family": fam, "study": pos["STUDY ACCESSION"], "locus": pos["assoc"].astype(str),
                                  "gene": pos["gene"], "weight": 1.0 / n_genes, "p": pos["P-VALUE"],
                                  "source": "positional"}))
    out = pd.concat(rows, ignore_index=True).astype({"p": float, "weight": float})
    out["mlogp"] = (-np.log10(out["p"].clip(lower=1e-300))).clip(upper=50)
    return out


def build() -> tuple[pd.DataFrame, pd.DataFrame]:
    sel = select_associations(load_catalog())
    trait_audit = (sel.groupby(["family", "DISEASE/TRAIT"]).size().rename("n_assoc")
                   .reset_index().sort_values(["family", "n_assoc"], ascending=[True, False]))
    out = pd.DataFrame(index=universe())

    # Primary: fine-mapped (L2G) gene assignment with positional fallback.
    loci = gene_weighted_loci(sel)
    loci["w_mlogp"] = loci["weight"] * loci["mlogp"]
    for fam in ("longevity", "ageing"):
        s = loci[loci["family"] == fam]
        out[f"gwas_{fam}_weighted_mlogp"] = s.groupby("gene")["w_mlogp"].max()
        out[f"gwas_{fam}_l2g_max"] = s[s["source"] == "l2g"].groupby("gene")["weight"].max()
        out[f"gwas_{fam}_n_studies"] = s[s["weight"] >= 0.5].groupby("gene")["study"].nunique()

    # Sensitivity: purely positional assignment (original layer).
    pos = _explode_genes(sel)
    pos["mlogp"] = (-np.log10(pos["P-VALUE"].clip(lower=1e-300))).clip(upper=50)
    for fam in ("longevity", "ageing"):
        s = pos[pos["family"] == fam]
        out[f"gwaspos_{fam}_max_mlogp"] = s.groupby("gene")["mlogp"].max()
        out[f"gwaspos_{fam}_n_studies"] = s.groupby("gene")["STUDY ACCESSION"].nunique()
    return out.fillna(0.0), trait_audit
