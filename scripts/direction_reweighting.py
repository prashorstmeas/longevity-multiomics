"""Class reweighting for the pro- vs anti-longevity direction model (Task B).

Usage:  uv run python scripts/direction_reweighting.py
Needs the baseline outputs (results/labels.parquet, data/processed/feature_matrix.parquet)
and the audit-augmented labels (results/augmented/labels.parquet) for the audit hold-out.

GenAge direction labels are ~37% pro, but mouse-supported genes are ~63% pro and the
curation audit found "RNAi shortens lifespan" (pro) results under-curated. Class weights
change the loss, not the features, so ranking (AUROC) is expected to move little; the
question is whether calibration and pro/anti calls improve.

Variants: gradient boosting and logistic regression, unweighted vs class_weight="balanced".
Evaluation (all on the baseline GenAge labels unless stated):
  cv_gene        5x3 repeated stratified CV, out-of-fold
  cv_community   Louvain-community-held-out CV, out-of-fold
  transfer_mouse train on non-mouse direction genes, test on mouse-supported genes
  audit_holdout  train on all direction genes, test on the 20 human genes labelled only by
                 the curation audit (never GenAge labels; 15 pro, 5 anti)
Metrics: AUROC, balanced accuracy and pro-call rate at P(pro) >= 0.5, Brier score,
expected calibration error (10 bins), mean P(pro) vs observed pro fraction.
"""

import json
from functools import partial

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score, brier_score_loss, roc_auc_score

from lmo import integrate, model
from lmo.evaluate import bootstrap_auc
from lmo.layers.interactome import RWR, adjacency, communities
from lmo.paths import PROC, RESULTS, ROOT

OUT = ROOT / "results" / "direction_reweighting"
PRIMARY = [c for cols in integrate.LAYERS.values() for c in cols]
VARIANTS = {
    "hgb": model.hgb,
    "hgb_balanced": partial(model.hgb, class_weight="balanced"),
    "logreg": model.logreg,
    "logreg_balanced": partial(model.logreg, class_weight="balanced"),
}


def ece(y: np.ndarray, p: np.ndarray, bins: int = 10) -> float:
    edges = np.linspace(0, 1, bins + 1)
    idx = np.clip(np.digitize(p, edges[1:-1]), 0, bins - 1)
    return float(sum(abs(y[idx == b].mean() - p[idx == b].mean()) * (idx == b).mean()
                     for b in range(bins) if (idx == b).any()))


def metrics(y: pd.Series, p: pd.Series) -> dict:
    y, p = y.to_numpy().astype(int), p.loc[y.index].to_numpy()
    lo, hi = bootstrap_auc(y, p, n=500)
    return {"n": len(y), "obs_pro": y.mean(), "auroc": roc_auc_score(y, p), "auroc_lo": lo, "auroc_hi": hi,
            "bal_acc_0.5": balanced_accuracy_score(y, p >= 0.5), "pro_call_rate_0.5": (p >= 0.5).mean(),
            "brier": brier_score_loss(y, p), "ece": ece(y, p), "mean_p_pro": p.mean()}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    X = pd.read_parquet(PROC / "feature_matrix.parquet")[PRIMARY]
    lab = pd.read_parquet(RESULTS / "labels.parquet")
    aug = pd.read_parquet(ROOT / "results" / "augmented" / "labels.parquet")
    dir_genes = lab.index[lab["direction"].isin(["pro", "anti"])]
    yB = (lab.loc[dir_genes, "direction"] == "pro").astype(int)
    seedB = {"rwr_pro": yB.astype(bool), "rwr_anti": ~yB.astype(bool)}
    rwr = RWR(adjacency(X.index))
    comm = communities(X.index)
    mouse = dir_genes[lab.loc[dir_genes, "species_support"].fillna("").str.contains("mouse")]
    audit = aug.index[(aug["label_source"] == "audit") & aug["direction"].isin(["pro", "anti"])]
    y_audit = (aug.loc[audit, "direction"] == "pro").astype(int)
    cand = pd.read_csv(RESULTS / "novel_candidates_convergent_top100.csv", index_col=0).index

    rows, calls = [], {}
    for name, fn in VARIANTS.items():
        print("variant", name, flush=True)
        cv = model.run_cv(X, yB, rwr, seedB, model_fn=fn)
        rows.append({"variant": name, "setting": "cv_gene", **metrics(yB, cv.oof)})
        cvc = model.run_cv(X, yB, rwr, seedB, model_fn=fn, cv_groups=comm)
        rows.append({"variant": name, "setting": "cv_community", **metrics(yB, cvc.oof)})
        pm = model.fit_predict(X, yB, dir_genes.difference(mouse), mouse, rwr, seedB, model_fn=fn)
        rows.append({"variant": name, "setting": "transfer_mouse", **metrics(yB.loc[mouse], pm)})
        full = model.fit_predict(X, yB, dir_genes, audit.union(cand), rwr, seedB, model_fn=fn)
        rows.append({"variant": name, "setting": "audit_holdout", **metrics(y_audit, full)})
        calls[name] = full.loc[cand]

    res = pd.DataFrame(rows)
    res.to_csv(OUT / "direction_reweighting_metrics.csv", index=False)
    c = pd.DataFrame(calls)
    c.to_csv(OUT / "candidate_p_pro_by_variant.csv")
    summary = {
        "label_pro_fraction": float(yB.mean()),
        "candidate_top100_pro_calls_at_0.5": {k: int((v >= 0.5).sum()) for k, v in calls.items()},
        "candidate_p_pro_rank_spearman_hgb_vs_balanced": float(c["hgb"].corr(c["hgb_balanced"], method="spearman")),
        "leads": c.loc[c.index.intersection(["RUNX2", "FIGN", "NCALD", "HIVEP3", "ZFPM2", "HSD17B12", "PLPP3",
                                             "NLGN1"])].round(3).to_dict(orient="index"),
    }
    with open(OUT / "summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=float)
    pd.set_option("display.width", 200)
    print(res.round(3).to_string(index=False))
    print(json.dumps(summary, indent=2, default=float))


if __name__ == "__main__":
    main()
