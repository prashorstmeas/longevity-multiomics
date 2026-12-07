"""GenAge label-curation audit (see src/lmo/audit.py).

Usage:  uv run python scripts/run_audit.py
Needs results/gene_scores.parquet from run_pipeline.py and the per-source screen tables in
data/curation/ (built by scripts/curation/*.py).
"""

import json

import pandas as pd

from lmo import audit
from lmo.paths import PROC, RESULTS


def main() -> None:
    rows = audit.resolve(audit.load_screens())
    unresolved = rows[rows["wbgene"].isna()]
    worm = audit.worm_gene_summary(rows)
    labels = pd.read_parquet(PROC / "labels.parquet")
    scores = pd.read_parquet(RESULTS / "gene_scores.parquet")
    hum = audit.human_impact(worm, labels)

    sig = worm[worm["audit_direction"] != "ns"]
    summary = {
        "rows": len(rows),
        "rows_unresolved_to_wormbase": len(unresolved),
        "rows_per_source": rows["source_id"].value_counts().to_dict(),
        "worm_genes_tested": len(worm),
        "worm_genes_significant": len(sig),
        "worm_genes_significant_by_direction": sig["audit_direction"].value_counts().to_dict(),
        "significant_in_genage": int(sig["in_genage"].sum()),
        "significant_missing_from_genage": int((~sig["in_genage"]).sum()),
        "missing_by_direction": sig.loc[~sig["in_genage"], "audit_direction"].value_counts().to_dict(),
        "missing_wildtype_vs_mutant_only": (
            sig.loc[~sig["in_genage"], "wildtype_sig"].map({True: "wildtype_or_non_mutant", False: "mutant_only"}).value_counts().to_dict()
            if "wildtype_sig" in sig.columns else {}
        ),
        "missing_by_evidence": sig.loc[~sig["in_genage"], "evidence"].value_counts().to_dict(),
        "missing_by_source": sig.loc[~sig["in_genage"], "sources"].value_counts().to_dict(),
        "human_orthologues_of_missing": int(hum["human"].nunique()),
        "human_already_labelled": int(hum.loc[hum["label_any"] == 1, "human"].nunique()),
        "human_newly_labelled": int(hum.loc[hum["label_any"] == 0, "human"].nunique()),
        "human_newly_labelled_strong": int(hum.loc[(hum["label_any"] == 0) & (hum["evidence"] == "strong"),
                                                   "human"].nunique()),
        "holdout": audit.holdout_validation(hum, scores),
        "genage_agreement_where_listed": audit.genage_agreement(worm).to_dict(),
    }

    # Which current "novel" candidates are actually uncurated positives?
    conv = pd.read_csv(RESULTS / "novel_candidates_convergent_top100.csv", index_col=0)
    conv["rank"] = range(1, len(conv) + 1)
    new = hum[hum["label_any"] == 0]
    hit = conv.join(new.groupby("human").agg(
        worm_genes=("worm_symbol", lambda s: ",".join(sorted(set(s)))),
        audit_direction=("audit_direction", lambda s: ",".join(sorted(set(s)))),
        evidence=("evidence", lambda s: ",".join(sorted(set(s)))),
        sources=("sources", lambda s: ",".join(sorted(set(",".join(s).split(",")))))), how="inner")
    summary["convergent_top100_that_are_uncurated_positives"] = hit.index.tolist()

    rows.to_csv(RESULTS / "genage_audit_rows_resolved.csv", index=False)
    worm.to_csv(RESULTS / "genage_audit_worm_genes.csv")
    hum.to_csv(RESULTS / "genage_audit_human_impact.csv", index=False)
    hit[["rank", "p_longevity", "p_pro", "direction_lean", "worm_genes", "audit_direction",
         "evidence", "sources"]].to_csv(RESULTS / "genage_audit_candidates_affected.csv")
    with open(RESULTS / "genage_audit_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(json.dumps(summary, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    if len(unresolved):
        print("Unresolved clones:", unresolved[["source_id", "sequence_name", "gene_name_as_printed"]]
              .drop_duplicates().to_string())


if __name__ == "__main__":
    main()
