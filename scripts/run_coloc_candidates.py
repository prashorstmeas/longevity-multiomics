"""Colocalisation direction across all 100 convergent candidates, with a calibration set.

Usage:  uv run python scripts/run_coloc_candidates.py
Outputs: results/coloc_candidates/

Two gene sets, same method as scripts/run_coloc.py (eQTL/sc-eQTL/pQTL, H4 >= 0.8,
signed betaRatio, anchor-checked trait orientation; >= 80% agreement for a call):

  calibration  labelled genes with a GenAge pro/anti direction. Agreement between the human
               colocalisation direction and the model-organism label tests whether the
               colocalisation direction carries longevity-direction information at all.
  candidates   the 100 convergent novel candidates (baseline run). Agreement with the
               model's direction lean / P(pro) tests whether the model's calls match human
               genetics.
"""

import json

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

from lmo import coloc
from lmo.evaluate import bootstrap_auc
from lmo.paths import RAW, RESULTS

OUT = RESULTS / "coloc_candidates"


def run(genes: set[str], studies: dict[str, dict]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    sids = coloc.studies_with_genes(studies, genes)
    tab, anchors = coloc.orientation_table(studies, sids)
    col = coloc.lead_colocalisations(sorted(genes), {s: studies[s] for s in sids})
    if col.empty:
        return tab, col, pd.DataFrame()
    col = coloc.call_direction(col, coloc.usable_orientation(tab))
    col["orientation_status"] = col["gwas_study"].map(dict(zip(tab["study"], tab["status"])))
    summ = coloc.summarise(col)
    summ["net"] = (summ["n_pro"] - summ["n_anti"]) / summ["colocs_signed"].replace(0, np.nan)
    summ["evidence_tier"] = tier(summ, col)
    return tab, col, summ


def tier(summ: pd.DataFrame, col: pd.DataFrame) -> pd.Series:
    """strong: >= 10 signed colocalisations in >= 2 QTL projects, all from orientation-checked
    studies (confirmed or inherited); moderate: >= 3 signed in >= 2 projects; else weak."""
    u = col[col["usable_for_direction"]]
    checked = u.groupby("gene")["orientation_status"].agg(
        lambda s: set(s) <= {"confirmed", "inherited from sibling factors"})
    t = pd.Series("weak", index=summ.index)
    mod = (summ["colocs_signed"] >= 3) & (summ["projects_signed"] >= 2)
    strong = (summ["colocs_signed"] >= 10) & (summ["projects_signed"] >= 2) & checked.reindex(summ.index).fillna(False)
    t[mod] = "moderate"
    t[strong] = "strong"
    t[~summ["coloc_direction"].isin(["pro", "anti"])] = ""
    return t


def agreement(called: pd.Series, reference: pd.Series) -> dict:
    """called/reference: 'pro'/'anti' Series on the same genes."""
    both = called.index.intersection(reference.index)
    c, r = called.loc[both], reference.loc[both]
    t = pd.crosstab(c, r).reindex(index=["pro", "anti"], columns=["pro", "anti"], fill_value=0)
    odds, p = stats.fisher_exact(t.to_numpy()) if len(both) else (np.nan, np.nan)
    return {"n": int(len(both)), "agree": int((c == r).sum()), "table_rows_coloc_cols_ref": t.to_dict(),
            "fisher_odds_ratio": float(odds), "fisher_p_two_sided": float(p)}


def auc(y01: pd.Series, score: pd.Series) -> dict | None:
    both = y01.index.intersection(score.dropna().index)
    y, s = y01.loc[both].to_numpy(), score.loc[both].to_numpy()
    if len(set(y)) < 2:
        return None
    lo, hi = bootstrap_auc(y, s, n=1000)
    return {"n": int(len(y)), "n_pro": int(y.sum()), "auroc": roc_auc_score(y, s), "ci95": [lo, hi]}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    studies = {f.stem: json.loads(f.read_text()) for f in (RAW / "opentargets").glob("GCST*.json")}
    lab = pd.read_parquet(RESULTS / "labels.parquet")
    scores = pd.read_parquet(RESULTS / "gene_scores.parquet")
    cand = pd.read_csv(RESULTS / "novel_candidates_convergent_top100.csv", index_col=0)
    summary = {}

    # Calibration: labelled genes.
    labelled = set(lab.index[lab["direction"].isin(["pro", "anti"])])
    tab_l, col_l, sum_l = run(labelled, studies)
    tab_l.to_csv(OUT / "orientation_labelled.csv", index=False)
    col_l.to_csv(OUT / "colocalisations_labelled.csv", index=False)
    sum_l.to_csv(OUT / "summary_labelled.csv")
    called_l = sum_l["coloc_direction"][sum_l["coloc_direction"].isin(["pro", "anti"])]
    ref = lab.loc[called_l.index, "direction"]
    mouse = lab.index[lab["species_support"].fillna("").str.contains("mouse")]
    summary["calibration"] = {
        "labelled_genes": len(labelled),
        "with_any_qtl_coloc": int(len(sum_l)),
        "with_direction_call": int(len(called_l)),
        "with_strong_call": int((sum_l["evidence_tier"] == "strong").sum()),
        "agreement_with_genage_strong_only": agreement(
            called_l[sum_l.loc[called_l.index, "evidence_tier"] == "strong"],
            ref[sum_l.loc[ref.index, "evidence_tier"] == "strong"]),
        "calls": called_l.value_counts().to_dict(),
        "agreement_with_genage": agreement(called_l, ref),
        "agreement_mouse_supported": agreement(called_l[called_l.index.isin(mouse)], ref[ref.index.isin(mouse)]),
        "auroc_net_coloc_vs_genage": auc((lab.loc[sum_l.index.intersection(labelled), "direction"] == "pro").astype(int),
                                         sum_l["net"]),
        "model_oof_p_pro_vs_coloc_call": auc((called_l == "pro").astype(int), scores["p_pro"]),
        "orientation_status_counts": tab_l["status"].value_counts().to_dict(),
    }

    # Candidates.
    genes = set(cand.index)
    tab_c, col_c, sum_c = run(genes, studies)
    tab_c.to_csv(OUT / "orientation_candidates.csv", index=False)
    col_c.to_csv(OUT / "colocalisations_candidates.csv", index=False)
    spec = coloc.locus_specificity(col_c["study_locus"].drop_duplicates().tolist()) if len(col_c) else pd.DataFrame()
    spec.to_csv(OUT / "locus_specificity_candidates.csv", index=False)
    sum_c = sum_c.reindex(cand.index)
    sum_c["coloc_direction"] = sum_c["coloc_direction"].fillna("no QTL colocalisation")
    out = cand[["p_longevity", "p_pro", "direction_lean", "robust_loo_top100"]].join(sum_c)
    out.insert(0, "rank", range(1, len(out) + 1))
    out.to_csv(OUT / "summary_candidates.csv")
    called_c = out["coloc_direction"][out["coloc_direction"].isin(["pro", "anti"])]
    lean = out.loc[called_c.index, "direction_lean"].map({"pro-longevity": "pro", "anti-longevity": "anti"})
    strong_c = called_c[out.loc[called_c.index, "evidence_tier"] == "strong"]
    summary["candidates"] = {
        "n": len(cand),
        "coloc_direction_counts": out["coloc_direction"].value_counts().to_dict(),
        "agreement_with_model_lean": agreement(called_c, lean.dropna()),
        "model_p_pro_vs_coloc_call": auc((called_c == "pro").astype(int), out["p_pro"]),
        "evidence_tier_counts": out.loc[called_c.index, "evidence_tier"].value_counts().to_dict(),
        "agreement_with_model_lean_strong_only": agreement(strong_c, lean.dropna()),
        "orientation_status_counts": tab_c["status"].value_counts().to_dict(),
        "calls": out.loc[called_c.index, ["rank", "coloc_direction", "evidence_tier", "n_pro", "n_anti", "tissues_signed",
                                          "projects_signed", "direction_lean", "p_pro"]]
                    .round(3).reset_index().to_dict(orient="records"),
    }
    with open(OUT / "summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(json.dumps(summary, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)))


if __name__ == "__main__":
    main()
