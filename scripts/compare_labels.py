"""Compare the baseline (GenAge) run with the curation-audit-augmented run.

Usage:  uv run python scripts/compare_labels.py
Needs results/ (baseline) and results/augmented/ (LMO_RESULTS=results/augmented
uv run python scripts/run_pipeline.py --augment-labels).

Cross-validated metrics on different label sets are not directly comparable, so the
key direction comparison scores both runs' out-of-fold P(pro) on the same genes:
those whose pro/anti label is identical under both label sets.
"""

import json

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from lmo.evaluate import bootstrap_auc
from lmo.paths import ROOT

BASE, AUG = ROOT / "results", ROOT / "results" / "augmented"
KEYS = ["task_a_hgb", "task_a_hgb_community_cv", "task_b_hgb", "task_b_hgb_community_cv",
        "task_b_logreg", "transfer_invertebrate_to_mouse", "label_free_score"]


def _auc(y, s, stratified: bool = False):
    y, s = np.asarray(y), np.asarray(s)
    if len(set(y)) < 2:
        return None
    lo, hi = bootstrap_auc(y, s, n=1000, stratified=stratified)
    return {"auroc": roc_auc_score(y, s), "ci95": [lo, hi], "n": len(y), "n_pro": int(y.sum())}


def main() -> None:
    mb = json.loads((BASE / "metrics.json").read_text())
    ma = json.loads((AUG / "metrics.json").read_text())
    out = {"labels": {"baseline": mb["labels"], "augmented": ma["labels"]},
           "metrics": {k: {"baseline": mb.get(k), "augmented": ma.get(k)} for k in KEYS}}

    lb, la = (pd.read_parquet(d / "labels.parquet") for d in (BASE, AUG))
    sb, sa = (pd.read_parquet(d / "gene_scores.parquet") for d in (BASE, AUG))

    # 1. Direction on a common gene set (same pro/anti label in both runs), out-of-fold in both.
    both = lb.index[lb["direction"].isin(["pro", "anti"]) & (lb["direction"] == la["direction"])]
    y = (lb.loc[both, "direction"] == "pro").astype(int)
    out["direction_common_genes"] = {"baseline": _auc(y, sb.loc[both, "p_pro"]),
                                     "augmented": _auc(y, sa.loc[both, "p_pro"])}
    mouse = both[lb.loc[both, "species_support"].fillna("").str.contains("mouse")]
    ym = (lb.loc[mouse, "direction"] == "pro").astype(int)
    out["direction_common_mouse_genes"] = {"baseline": _auc(ym, sb.loc[mouse, "p_pro"]),
                                           "augmented": _auc(ym, sa.loc[mouse, "p_pro"])}

    # 2. Audit-only genes: zero-shot in baseline vs out-of-fold in augmented.
    aud = la.index[(la["label_source"] == "audit") & la["direction"].isin(["pro", "anti"])]
    ya = (la.loc[aud, "direction"] == "pro").astype(int)
    out["direction_audit_genes"] = {"baseline_zero_shot": _auc(ya, sb.loc[aud, "p_pro"], stratified=True),
                                    "augmented_out_of_fold": _auc(ya, sa.loc[aud, "p_pro"], stratified=True)}

    # 3. Genes whose label changed (existing labels that gained audit votes).
    changed = la.index[(lb["direction"].fillna("none") != la["direction"].fillna("none"))
                       & (lb["label_any"] == 1)]
    out["existing_labels_changed"] = (pd.crosstab(lb.loc[changed, "direction"], la.loc[changed, "direction"])
                                      .to_dict())

    # 4. Prior-shift check: mean P(pro) over all unlabelled genes.
    unl = la.index[la["label_any"] == 0]
    out["mean_p_pro_unlabelled"] = {"baseline": float(sb.loc[unl, "p_pro"].mean()),
                                    "augmented": float(sa.loc[unl, "p_pro"].mean())}

    # 5. Candidates.
    cb, ca = (pd.read_csv(d / "novel_candidates_convergent_top100.csv", index_col=0) for d in (BASE, AUG))
    cb["rank"], ca["rank"] = range(1, len(cb) + 1), range(1, len(ca) + 1)
    out["candidates"] = {
        "top100_overlap": len(set(cb.index) & set(ca.index)),
        "dropped": sorted(set(cb.index) - set(ca.index)),
        "added": sorted(set(ca.index) - set(cb.index)),
        "direction_lean_changes_in_overlap": int((cb.loc[cb.index.intersection(ca.index), "direction_lean"]
                                                  != ca.loc[cb.index.intersection(ca.index), "direction_lean"]).sum()),
    }
    leads = ["RUNX2", "FIGN", "NCALD", "HIVEP3", "ZFPM2", "HSD17B12", "PLPP3", "NLGN1"]
    out["leads"] = {g: {"baseline_rank": int(cb.at[g, "rank"]) if g in cb.index else None,
                        "augmented_rank": int(ca.at[g, "rank"]) if g in ca.index else None,
                        "baseline_p_pro": float(sb.at[g, "p_pro"]), "augmented_p_pro": float(sa.at[g, "p_pro"])}
                    for g in leads}

    with open(AUG / "comparison.json", "w") as fh:
        json.dump(out, fh, indent=2, default=float)
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
