"""Attach the driving GWAS loci (fine-mapped where possible) to the top convergent candidates."""

import warnings

import pandas as pd

from lmo.layers import genomics
from lmo.paths import RESULTS

warnings.filterwarnings("ignore")

cand = pd.read_csv(RESULTS / "novel_candidates_convergent_top100.csv", index_col=0)
sel = genomics.select_associations(genomics.load_catalog())
loci = genomics.gene_weighted_loci(sel)
trait = sel.drop_duplicates("STUDY ACCESSION").set_index("STUDY ACCESSION")["DISEASE/TRAIT"]
loci["trait"] = loci["study"].map(trait)
loci = loci[loci["gene"].isin(cand.index) & (loci["weight"] >= 0.1)]
loci["score"] = loci["weight"] * loci["mlogp"]
out = (loci.sort_values("score", ascending=False).groupby("gene")
       .apply(lambda d: "; ".join(f"{t} (p={p:.0e}, {src} w={w:.2f})" for t, p, src, w in
                                  d.drop_duplicates("trait")[["trait", "p", "source", "weight"]].head(3).itertuples(index=False)),
              include_groups=False).rename("gwas_traits"))
cand = cand.drop(columns=["gwas_traits"], errors="ignore").join(out)
# Symbols that are common abbreviations make PubMed counts meaningless.
# A symbol is ambiguous when most of its title/abstract hits lack gene-context words.
cand["pubmed_symbol_ambiguous"] = (cand["pubmed_gene_context"] / cand["pubmed_gene"].clip(lower=1)) < 0.3
cand.to_csv(RESULTS / "novel_candidates_convergent_top100.csv")
print(cand.loc[cand["gwas_traits"].notna(), "gwas_traits"].head(30).to_string())
