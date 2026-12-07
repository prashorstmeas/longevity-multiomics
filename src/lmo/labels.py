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
# Verified 1-to-1 MGI/FlyBase/WormBase renames absent from raw GenAge symbols.
MODEL_RENAMED = {
    ("mouse", "arntl"): "bmal1",
    ("mouse", "g6pd"): "g6pdx",
    ("fly", "sir2"): "sirt1",
    ("fly", "tor"): "mtor",
    ("fly", "rpd3"): "hdac1",
    ("fly", "sod"): "sod1",
    ("fly", "akt1"): "akt",
    ("fly", "aut1"): "atg3",
    ("fly", "ef1alpha48d"): "eef1\u03b11",
    ("fly", "trxr-1"): "trxr1",
    ("worm", "dic-1"): "ints-6",
}
GREEK = {"alpha": "\u03b1", "beta": "\u03b2", "gamma": "\u03b3", "delta": "\u03b4", "epsilon": "\u03b5"}


def orthology(reciprocal: bool = False) -> pd.DataFrame:
    o = pd.read_csv(RAW / "ortho" / "alliance_orthology.tsv.gz", sep="\t", comment="#", dtype=str)
    o = o[(o["Gene2SpeciesName"] == "Homo sapiens") & o["Gene1SpeciesName"].isin(SPECIES)]
    o = o.assign(
        species=o["Gene1SpeciesName"].map(SPECIES),
        n_algos=o["AlgorithmsMatch"].astype(int),
        human=map_symbols(o["Gene2Symbol"]),
    )
    keep = (o["IsBestScore"] == "Yes") & (o["n_algos"] >= MIN_ALGOS)
    if reciprocal:
        keep &= o["IsBestRevScore"] == "Yes"
    o = o[keep].dropna(subset=["human"])
    return o[["species", "Gene1Symbol", "human", "n_algos"]].rename(columns={"Gene1Symbol": "model_symbol"})


def _normalise_model_key(species: str, symbol: str, entrez, o_keys: set[str]) -> str:
    """Resolve a GenAge/GenDR model-organism symbol to its Alliance key ('species|symbol')."""
    sym = str(symbol).strip().lower()
    raw_key = f"{species}|{sym}"
    if raw_key in o_keys:
        return raw_key
    renamed = MODEL_RENAMED.get((species, sym))
    if renamed and f"{species}|{renamed}" in o_keys:
        return f"{species}|{renamed}"
    if species == "fly":
        g = sym
        for ascii_name, ch in GREEK.items():
            g = g.replace(ascii_name, ch)
        if f"fly|{g}" in o_keys:
            return f"fly|{g}"
    if species == "worm":
        from . import audit

        _, cur = audit.resolve_worm_entry(symbol, entrez)
        if isinstance(cur, str) and f"worm|{cur.lower()}" in o_keys:
            return f"worm|{cur.lower()}"
    return raw_key


def paralogue_groups(genes: pd.Index, base_groups: pd.Series | None = None,
                     reciprocal: bool = False) -> pd.Series:
    """Connected-component group IDs merging human paralogues that share any model orthologue
    (and optionally existing base_groups such as Louvain network communities)."""
    import itertools

    import networkx as nx

    G = nx.Graph()
    G.add_nodes_from(genes)
    o = orthology(reciprocal=reciprocal)
    o = o[o["human"].isin(genes)]
    o["key"] = o["species"] + "|" + o["model_symbol"].str.lower()
    for _, grp in o.groupby("key")["human"]:
        hs = list(dict.fromkeys(grp))
        for a, b in itertools.pairwise(hs):
            G.add_edge(a, b)
    if base_groups is not None:
        bg = base_groups.reindex(genes).dropna()
        for _, grp in bg.groupby(bg):
            hs = list(grp.index)
            for a, b in itertools.pairwise(hs):
                G.add_edge(a, b)
    out = pd.Series(-1, index=genes, name="paralogue_group")
    for cid, comp in enumerate(nx.connected_components(G)):
        out.loc[list(comp)] = cid
    return out


def audit_additions() -> pd.DataFrame:
    """Worm genes with a significant RNAi lifespan effect in the curated screens but absent
    from GenAge (see audit.py), as GenAge-style rows. Genes with conflicting directions are skipped."""
    from . import audit  # local import: audit depends on this module

    w = audit.worm_gene_summary(audit.resolve(audit.load_screens()))
    w = w[~w["in_genage"] & w["audit_direction"].isin(["pro", "anti"])]
    return pd.DataFrame({
        "symbol": w["worm_symbol"].to_numpy(),
        "entrez gene id": pd.NA,
        "organism": "Caenorhabditis elegans",
        "longevity influence": w["audit_direction"].map({"pro": "Pro-Longevity", "anti": "Anti-Longevity"}).to_numpy(),
        "label_source": "audit",
    })


def build_labels(augment: bool = False, reciprocal: bool = False) -> tuple[pd.DataFrame, dict]:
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

    o = orthology(reciprocal=reciprocal)
    key_o = o["species"] + "|" + o["model_symbol"].str.lower()
    o = o.assign(key=key_o)
    o_keys = set(key_o)
    entrez_col = m["entrez gene id"] if "entrez gene id" in m.columns else [None] * len(m)
    m = m.assign(key=[_normalise_model_key(sp, sym, eid, o_keys)
                      for sp, sym, eid in zip(m["species"], m["symbol"], entrez_col)])
    j = m.merge(o[["key", "human"]], on="key", how="left")
    stats["model_genes_without_human_orthologue"] = int(j.groupby("key")["human"].apply(lambda s: s.isna().all()).sum())
    j = j.dropna(subset=["human"]).drop_duplicates(["key", "human", "longevity influence"])

    piv = (j.assign(d=j["longevity influence"].map({"Pro-Longevity": "n_pro", "Anti-Longevity": "n_anti"}))
             .groupby(["human", "d"]).size().unstack(fill_value=0))
    species_support = j.groupby("human")["species"].agg(lambda s: ",".join(sorted(set(s))))
    label_source = j.groupby("human")["label_source"].agg(
        lambda s: "audit" if set(s) == {"audit"} else ("genage" if set(s) == {"genage"} else "mixed")
    )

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
        "reciprocal_orthology": reciprocal,
        "audit_model_genes_added": int((m["label_source"] == "audit").sum()),
        "human_genes_labelled_only_by_audit": int((lab["label_source"] == "audit").sum()),
        "human_genes_mixed_genage_and_audit": int((lab["label_source"] == "mixed").sum()),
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
    # Mammal/human/cell evidence only: exclude entries with any model-organism justification.
    non_model = h[why.str.contains("mammal|human|cell", regex=True) & ~why.str.contains("model", regex=True)]
    gendr = pd.read_csv(RAW / "hagr" / "diet_dataset" / "gendr_manipulations.csv", usecols=[1, 2])
    gendr.columns = ["symbol", "species"]
    # GenDR genes are model-organism genes; map via the same orthology to human.
    o = orthology()
    o_key = o["species"] + "|" + o["model_symbol"].str.lower()
    o_keys = set(o_key)
    sp = gendr["species"].map(SPECIES)
    valid = sp.notna() & gendr["symbol"].notna()
    g_keys = {_normalise_model_key(s, sym, None, o_keys)
              for s, sym in zip(sp[valid], gendr.loc[valid, "symbol"])}
    gendr_h = set(o.loc[o_key.isin(g_keys), "human"])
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
