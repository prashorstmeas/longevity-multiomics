"""Training labels: GenAge model-organism longevity genes mapped to human orthologues.

GenAge (models) annotates each manipulated gene as Pro-Longevity (the gene
promotes longevity: loss shortens / gain extends lifespan) or Anti-Longevity
(loss extends / gain shortens lifespan). We transfer these calls to human
genes through Alliance of Genome Resources orthology, keeping only best-scoring
orthologue pairs supported by >= MIN_ALGOS prediction algorithms.

Human-level label per gene:
  n_pro / n_anti   number of distinct model genes (across species) per direction
  label_any        1 if the gene has any pro or anti evidence
  direction        "pro", "anti" or "conflict" (both directions with no majority)
  conserved        1 if the gene has an orthologue in any GenAge model organism,
                   i.e. it *could* have been labelled. Defines the PU training universe.

S. pombe and other organisms absent from the Alliance file are dropped (reported).
"""

import pandas as pd

from .genes import map_symbols, universe
from .paths import PROC, RAW

SPECIES = {
    "Saccharomyces cerevisiae": "yeast",
    "Caenorhabditis elegans": "worm",
    "Drosophila melanogaster": "fly",
    "Mus musculus": "mouse",
}
MIN_ALGOS = 3


def orthology() -> pd.DataFrame:
    o = pd.read_csv(RAW / "ortho" / "alliance_orthology.tsv.gz", sep="\t", comment="#", dtype=str)
    o = o[(o["Gene2SpeciesName"] == "Homo sapiens") & o["Gene1SpeciesName"].isin(SPECIES)]
    o = o.assign(
        species=o["Gene1SpeciesName"].map(SPECIES),
        n_algos=o["AlgorithmsMatch"].astype(int),
        human=map_symbols(o["Gene2Symbol"]),
    )
    o = o[(o["IsBestScore"] == "Yes") & (o["n_algos"] >= MIN_ALGOS)].dropna(subset=["human"])
    return o[["species", "Gene1Symbol", "human", "n_algos"]].rename(columns={"Gene1Symbol": "model_symbol"})


def audit_additions() -> pd.DataFrame:
    """Worm genes with a significant RNAi lifespan effect in the curated screens but absent
    from GenAge (see audit.py), as GenAge-style rows. Genes with conflicting directions are skipped."""
    from . import audit  # local import: audit depends on this module

    w = audit.worm_gene_summary(audit.resolve(audit.load_screens()))
    w = w[~w["in_genage"] & w["audit_direction"].isin(["pro", "anti"])]
    return pd.DataFrame({
        "symbol": w["worm_symbol"].to_numpy(),
        "organism": "Caenorhabditis elegans",
        "longevity influence": w["audit_direction"].map({"pro": "Pro-Longevity", "anti": "Anti-Longevity"}).to_numpy(),
        "label_source": "audit",
    })


def build_labels(augment: bool = False) -> tuple[pd.DataFrame, dict]:
    """GenAge-derived human labels; augment=True adds the curation-audit worm genes."""
    m = pd.read_csv(RAW / "hagr" / "genes_models_genes" / "genage_models.csv")
    m = m[m["longevity influence"].isin(["Pro-Longevity", "Anti-Longevity"])].assign(label_source="genage")
    if augment:
        add = audit_additions()
        m = pd.concat([m, add], ignore_index=True)
    m = m.assign(species=m["organism"].map(SPECIES))
    stats = {"genage_model_genes_directional": len(m),
             "dropped_unsupported_species": int(m["species"].isna().sum())}
    m = m.dropna(subset=["species"])

    o = orthology()
    key_o = o["species"] + "|" + o["model_symbol"].str.lower()
    o = o.assign(key=key_o)
    m = m.assign(key=m["species"] + "|" + m["symbol"].str.lower())
    j = m.merge(o[["key", "human"]], on="key", how="left")
    stats["model_genes_without_human_orthologue"] = int(j.groupby("key")["human"].apply(lambda s: s.isna().all()).sum())
    j = j.dropna(subset=["human"]).drop_duplicates(["key", "human", "longevity influence"])

    piv = (j.assign(d=j["longevity influence"].map({"Pro-Longevity": "n_pro", "Anti-Longevity": "n_anti"}))
             .groupby(["human", "d"]).size().unstack(fill_value=0))
    species_support = j.groupby("human")["species"].agg(lambda s: ",".join(sorted(set(s))))
    # "audit" only when every supporting model gene came from the curation audit.
    label_source = j.groupby("human")["label_source"].agg(lambda s: "audit" if set(s) == {"audit"} else "genage")

    lab = pd.DataFrame(index=universe())
    lab = lab.join(piv).fillna(0).astype(int)
    lab["species_support"] = species_support.reindex(lab.index)
    lab["label_source"] = label_source.reindex(lab.index)
    lab["label_any"] = ((lab["n_pro"] + lab["n_anti"]) > 0).astype(int)
    lab["direction"] = pd.NA
    lab.loc[lab["n_pro"] > lab["n_anti"], "direction"] = "pro"
    lab.loc[lab["n_anti"] > lab["n_pro"], "direction"] = "anti"
    lab.loc[(lab["label_any"] == 1) & (lab["n_pro"] == lab["n_anti"]), "direction"] = "conflict"
    lab["conserved"] = lab.index.isin(set(o["human"])).astype(int)
    lab.index.name = "gene"

    stats.update({
        "augmented": augment,
        "audit_model_genes_added": int((m["label_source"] == "audit").sum()),
        "human_genes_labelled_only_by_audit": int((lab["label_source"] == "audit").sum()),
        "human_genes_labelled": int(lab["label_any"].sum()),
        "human_pro": int((lab["direction"] == "pro").sum()),
        "human_anti": int((lab["direction"] == "anti").sum()),
        "human_conflict": int((lab["direction"] == "conflict").sum()),
        "conserved_universe": int(lab["conserved"].sum()),
        "protein_coding_universe": len(lab),
    })
    return lab, stats


def validation_sets() -> dict[str, set[str]]:
    """Independent evidence sets that are *not* used as features or labels."""
    h = pd.read_csv(RAW / "hagr" / "genes_human_genes" / "genage_human.csv")
    h["gene"] = map_symbols(h["symbol"])
    why = h["why"].fillna("")
    # Human/mammal/cell evidence only: excludes entries justified purely by model organisms.
    non_model = h[why.str.contains("mammal|human|cell", regex=True)]
    gendr = pd.read_csv(RAW / "hagr" / "diet_dataset" / "gendr_manipulations.csv", usecols=[1, 2])
    gendr.columns = ["symbol", "species"]
    # GenDR genes are model-organism genes; map via the same orthology to human.
    o = orthology()
    sp = gendr["species"].map(SPECIES)
    key = sp + "|" + gendr["symbol"].astype(str).str.lower()
    o_key = o["species"] + "|" + o["model_symbol"].str.lower()
    gendr_h = set(o.loc[o_key.isin(set(key.dropna())), "human"])
    gendr_h |= set(map_symbols(gendr.loc[gendr["species"] == "Homo sapiens", "symbol"]).dropna())
    return {
        "genage_human_all": set(h["gene"].dropna()),
        "genage_human_mammal_cell_human": set(non_model["gene"].dropna()),
        "gendr_dr_genes": gendr_h,
    }


if __name__ == "__main__":
    lab, stats = build_labels()
    lab.to_parquet(PROC / "labels.parquet")
    for k, v in stats.items():
        print(f"{k}: {v}")
