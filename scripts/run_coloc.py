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
# Foote et al. 2025 frailty factors come from one genomic-SEM model with a shared orientation.
SIBLING_STUDIES = {"GCST90624046", "GCST90624047", "GCST90624048", "GCST90624049",
                   "GCST90624050", "GCST90624051"}


def main() -> None:
    studies = {f.stem: json.loads(f.read_text()) for f in (RAW / "opentargets").glob("GCST*.json")}
    lead_studies = sorted({sid for sid, st in studies.items() for cs in st["credible_sets"]
                           for p in cs["l2GPredictions"]["rows"]
                           if p["target"]["approvedSymbol"] in LEADS and p["score"] >= 0.2})

    # 1. Orientation: expected from the trait definition, checked against anchor variants.
    alleles = coloc.exposure_alleles()
    anchors = pd.DataFrame([r for sid in lead_studies for r in
                            coloc.anchor_orientation(sid, studies[sid])
                            + coloc.exposure_orientation(sid, studies[sid], alleles)])
    anchors.to_csv(RESULTS / "coloc_orientation_anchors.csv", index=False)
    rows = []
    for sid in lead_studies:
        exp = coloc.expected_orientation(studies[sid]["traitFromSource"])
        a = anchors[anchors["study"] == sid] if len(anchors) else anchors
        n, agree = len(a), int((a["implied_orientation"] == exp).sum()) if len(a) else 0
        if n == 0:
            sib = anchors[anchors["study"].isin(SIBLING_STUDIES)] if sid in SIBLING_STUDIES else pd.DataFrame()
            status = ("inherited from sibling factors" if len(sib) and (sib["implied_orientation"] == exp).mean() >= 0.8
                      else "unverified (definition only)")
        else:
            status = "confirmed" if agree / n >= 0.75 else "contradicted" if agree / n <= 0.25 else "mixed"
        rows.append({"study": sid, "trait": studies[sid]["traitFromSource"], "expected_orientation": exp,
                     "n_anchors": n, "n_agree": agree, "status": status})
    orient_tab = pd.DataFrame(rows)
    orient_tab.to_csv(RESULTS / "coloc_orientation.csv", index=False)
    usable = orient_tab[orient_tab["status"] != "contradicted"]
    orientation = dict(zip(usable["study"], usable["expected_orientation"]))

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
