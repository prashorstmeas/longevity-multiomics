"""Attach the driving GWAS traits to the top convergent candidates."""

import re
import warnings

import pandas as pd

from lmo.layers import genomics
from lmo.paths import RESULTS

warnings.filterwarnings("ignore")

cand = pd.read_csv(RESULTS / "novel_candidates_convergent_top100.csv", index_col=0)
df = genomics.load_catalog()
df = df[df["P-VALUE"] <= 5e-8]
trait = df["DISEASE/TRAIT"].fillna("") + " | " + df["MAPPED_TRAIT"].fillna("")
keep = (trait.str.contains(genomics.AGEING.pattern, flags=re.I) | trait.str.contains(genomics.LONGEVITY.pattern, flags=re.I)) \
    & ~trait.str.contains(genomics.EXCLUDE.pattern, flags=re.I)
hits = genomics._explode_genes(df[keep])
hits = hits[hits["gene"].isin(cand.index)]
out = (hits.sort_values("P-VALUE").groupby("gene")
       .apply(lambda d: "; ".join(f"{t} (p={p:.0e}, {s})" for t, p, s in
                                  d.drop_duplicates("DISEASE/TRAIT")[["DISEASE/TRAIT", "P-VALUE", "SNPS"]].head(3).itertuples(index=False)),
              include_groups=False).rename("gwas_traits"))
cand = cand.join(out)
# Symbols that are common abbreviations make PubMed counts meaningless.
cand["pubmed_symbol_ambiguous"] = cand["pubmed_gene"] > 20000
cand.to_csv(RESULTS / "novel_candidates_convergent_top100.csv")
print(cand.loc[cand["gwas_traits"].notna(), "gwas_traits"].head(30).to_string())
