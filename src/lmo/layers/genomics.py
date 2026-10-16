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
    r"survival to (?:age|old)|centenarian|attained age", re.I)
AGEING = re.compile(
    r"epigenetic age|(?:dna ?m|intrinsic|extrinsic|grimage|phenoage|hannum|horvath).*accelerat|"
    r"age acceleration|frailty|telomere length|biological age|phenotypic age|facial aging|facial ageing|"
    r"perceived age|aging rate|ageing rate|pace of aging", re.I)
EXCLUDE = re.compile(r"cancer|tumou?r|carcinoma|leukemia|lymphoma|transplant|sepsis|covid|hiv|graft|"
                     r"progression-free|cirrhosis|heart failure|stroke|melanoma|glioma|myeloma|"
                     r"reproductive|accelerometer|physical activity", re.I)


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
    fam[trait.str.contains(AGEING.pattern, flags=re.I, regex=True)] = "ageing"
    fam[trait.str.contains(LONGEVITY.pattern, flags=re.I, regex=True)] = "longevity"
    excl = trait.str.contains(EXCLUDE.pattern, flags=re.I, regex=True) & ~trait.str.contains(
        r"^[^|]*(?:longevity|parental lifespan)", case=False, regex=True
    )
    fam[excl] = pd.NA
    sel = df.assign(family=fam).dropna(subset=["family", "P-VALUE"])
    return sel[sel["P-VALUE"] <= 5e-8]


def build() -> tuple[pd.DataFrame, pd.DataFrame]:
    sel = select_associations(load_catalog())
    trait_audit = (sel.groupby(["family", "DISEASE/TRAIT"]).size().rename("n_assoc")
                   .reset_index().sort_values(["family", "n_assoc"], ascending=[True, False]))
    sel = _explode_genes(sel)
    sel["mlogp"] = (-np.log10(sel["P-VALUE"].clip(lower=1e-300))).clip(upper=50)
    out = pd.DataFrame(index=universe())
    for fam_name in ("longevity", "ageing"):
        s = sel[sel["family"] == fam_name]
        out[f"gwas_{fam_name}_max_mlogp"] = s.groupby("gene")["mlogp"].max()
        out[f"gwas_{fam_name}_n_studies"] = s.groupby("gene")["STUDY ACCESSION"].nunique()
    return out.fillna(0.0), trait_audit
