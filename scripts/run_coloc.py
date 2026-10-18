"""eQTL/pQTL colocalisation direction evidence for the lead candidates.

Usage:  uv run python scripts/run_coloc.py
Uses the cached Open Targets GWAS credible sets (data/raw/opentargets/*.json, fetched by
the pipeline) and fetches colocalisations into data/raw/opentargets/coloc/.

Outputs (results/):
  coloc_orientation.csv           per GWAS study: expected orientation, anchor evidence, status
  coloc_orientation_anchors.csv   every anchor variant used for the orientation check
  coloc_lead_colocalisations.csv  every QTL colocalisation for a lead gene at its own GWAS loci
  coloc_locus_specificity.csv     other genes with strong expression colocalisation per locus
  coloc_direction_summary.csv     per lead: counts and the colocalisation direction call
"""

import json

import pandas as pd

from lmo import coloc
from lmo.paths import RAW, RESULTS

LEADS = ["RUNX2", "FIGN", "NCALD", "HIVEP3", "ZFPM2", "HSD17B12", "PLPP3", "NLGN1"]


def main() -> None:
    studies = {f.stem: json.loads(f.read_text()) for f in (RAW / "opentargets").glob("GCST*.json")}
    lead_studies = coloc.studies_with_genes(studies, set(LEADS))

    # 1. Orientation: expected from the trait definition, checked against anchor variants.
    orient_tab, anchors = coloc.orientation_table(studies, lead_studies)
    anchors.to_csv(RESULTS / "coloc_orientation_anchors.csv", index=False)
    orient_tab.to_csv(RESULTS / "coloc_orientation.csv", index=False)
    orientation = coloc.usable_orientation(orient_tab)

    # 2. Lead colocalisations and direction calls.
    col = coloc.lead_colocalisations(LEADS, {s: studies[s] for s in lead_studies})
    col = coloc.call_direction(col, orientation)
    col["orientation_status"] = col["gwas_study"].map(dict(zip(orient_tab["study"], orient_tab["status"])))
    col.to_csv(RESULTS / "coloc_lead_colocalisations.csv", index=False)

    # 3. Locus specificity.
    loci = col[["gene", "trait", "study_locus"]].drop_duplicates()
    spec = loci.merge(coloc.locus_specificity(loci["study_locus"].tolist()), on="study_locus")
    spec.to_csv(RESULTS / "coloc_locus_specificity.csv", index=False)

    # 4. Summary per lead.
    summ = coloc.summarise(col).reindex(LEADS)
    other = spec.assign(others=spec.apply(lambda r: ";".join(g for g in r["genes_with_strong_expr_coloc"].split(";")
                                                             if g and g != r["gene"]), axis=1))
    summ["other_genes_colocalising"] = other.groupby("gene")["others"].agg(
        lambda s: ";".join(sorted({g for x in s for g in x.split(";") if g})))
    summ["coloc_direction"] = summ["coloc_direction"].fillna("no QTL colocalisation")
    summ.to_csv(RESULTS / "coloc_direction_summary.csv")
    pd.set_option("display.width", 220)
    print(orient_tab.to_string(index=False))
    print(summ.drop(columns=["traits"]).to_string())


if __name__ == "__main__":
    main()
