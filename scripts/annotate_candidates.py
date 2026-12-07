"""Attach the driving GWAS loci (fine-mapped where possible) to the top convergent candidates."""

import pandas as pd

from lmo.layers import genomics
from lmo.paths import RESULTS


def annotate(cand: pd.DataFrame, loci: pd.DataFrame, trait_map: pd.Series) -> pd.DataFrame:
    """Attach top driving GWAS traits (matching genomics.py's l2g >= 0.05 floor) and PubMed ambiguity."""
    loci = loci[loci["gene"].isin(cand.index) & (loci["weight"] >= 0.05)].copy()
    if loci.empty:
        out = pd.Series(dtype=str, name="gwas_traits")
    else:
        loci["trait"] = loci["study"].map(trait_map)
        loci["score"] = loci["weight"] * loci["mlogp"]
        out = (loci.sort_values("score", ascending=False).groupby("gene")
               .apply(lambda d: "; ".join(f"{t} (p={p:.0e}, {src} w={w:.2f})" for t, p, src, w in
                                          d.drop_duplicates("trait")[["trait", "p", "source", "weight"]].head(3).itertuples(index=False)),
                      include_groups=False).rename("gwas_traits"))
    cand = cand.drop(columns=["gwas_traits"], errors="ignore").join(out)
    # A symbol is flagged ambiguous only when it has >= 10 total PubMed hits and < 30% carry
    # gene-context words (so truly unstudied 0-hit genes or failed lookups are never flagged).
    if {"pubmed_gene", "pubmed_gene_context"}.issubset(cand.columns):
        total = pd.to_numeric(cand["pubmed_gene"], errors="coerce")
        ctx = pd.to_numeric(cand["pubmed_gene_context"], errors="coerce")
        cand["pubmed_symbol_ambiguous"] = (total >= 10) & ((ctx / total.clip(lower=1)) < 0.3)
    return cand


def main() -> None:
    cand = pd.read_csv(RESULTS / "novel_candidates_convergent_top100.csv", index_col=0)
    sel = genomics.select_associations(genomics.load_catalog())
    loci = genomics.gene_weighted_loci(sel)
    trait = sel.drop_duplicates("STUDY ACCESSION").set_index("STUDY ACCESSION")["DISEASE/TRAIT"]
    cand = annotate(cand, loci, trait)
    cand.to_csv(RESULTS / "novel_candidates_convergent_top100.csv")
    print(cand.loc[cand["gwas_traits"].notna(), "gwas_traits"].head(30).to_string())


if __name__ == "__main__":
    main()
