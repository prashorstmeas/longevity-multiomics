"""End-to-end pipeline: layers -> labels -> integration -> evaluation -> candidates.

Usage:  uv run python scripts/run_pipeline.py [--skip-pubmed]
Outputs land in results/ (tables, metrics.json) and data/processed/ (caches).
"""

import argparse
import json
import warnings

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from lmo import evaluate, integrate, literature, model
from lmo.genes import gene_groups
from lmo.labels import build_labels, paralogue_groups, validation_sets
from lmo.layers import genomics, opentargets
from lmo.layers.interactome import RWR, adjacency, communities
from lmo.paths import PROC, RESULTS

warnings.filterwarnings("ignore", category=UserWarning)

PRIMARY = [c for cols in integrate.LAYERS.values() for c in cols]


def main(skip_pubmed: bool, augment: bool = False) -> None:
    metrics: dict = {}

    # ---------------------------------------------------------------- data
    lab, lab_stats = build_labels(augment=augment)
    lab.to_parquet(RESULTS / "labels.parquet")
    if not augment:
        lab.to_parquet(PROC / "labels.parquet")  # baseline labels are what the curation audit compares against
    metrics["labels"] = lab_stats
    X = integrate.feature_matrix()
    X.to_parquet(PROC / "feature_matrix.parquet")
    metrics["feature_coverage"] = X.notna().mean().round(3).to_dict()
    ev = integrate.label_free_score(X)

    uni = lab.index[lab["conserved"] == 1]
    yA = lab.loc[uni, "label_any"]
    dir_genes = lab.index[lab["direction"].isin(["pro", "anti"])]
    yB = (lab.loc[dir_genes, "direction"] == "pro").astype(int)

    # ------------------------------------------------------- GWAS audit & coverage
    sel_gwas = genomics.select_associations(genomics.load_catalog())
    trait_audit = (sel_gwas.groupby(["family", "DISEASE/TRAIT"]).size().rename("n_assoc")
                   .reset_index().sort_values(["family", "n_assoc"], ascending=[True, False]))
    trait_audit.to_csv(RESULTS / "gwas_trait_audit.csv", index=False)
    ot_cov = opentargets.coverage(sorted(sel_gwas["STUDY ACCESSION"].unique()))
    ot_cov.to_csv(RESULTS / "opentargets_coverage.csv", index=False)

    # ------------------------------------------------------- univariate tests
    uv_prim = pd.concat([evaluate.univariate(X[PRIMARY], yA, "labelled_vs_unlabelled"),
                         evaluate.univariate(X[PRIMARY], yB, "pro_vs_anti")])
    uv_cur = pd.concat([evaluate.univariate(X[integrate.CURATED], yA, "labelled_vs_unlabelled"),
                        evaluate.univariate(X[integrate.CURATED], yB, "pro_vs_anti")])
    uv = pd.concat([uv_prim.assign(group="primary"), uv_cur.assign(group="curated")])
    uv.to_csv(RESULTS / "univariate_associations.csv", index=False)

    # ------------------------------------------------------ label-free score
    def _layer_auc(y: pd.Series, series: pd.Series) -> float:
        ok = series.notna()
        return float(roc_auc_score(y[ok], series[ok]))

    s = ev.loc[uni, "label_free_score"].fillna(0)
    metrics["label_free_score"] = {
        "auroc_task_a": roc_auc_score(yA, s), "auprc_task_a": average_precision_score(yA, s),
        # Evaluate ev_proteomics within SomaScan-measured proteins (notna) to avoid platform bias.
        **{f"auroc_{c}": _layer_auc(yA, ev.loc[uni, c]) for c in ev.columns if c.startswith("ev_")},
    }
    # Does human ageing-omics evidence track the evolutionary distance of the label source?
    sp_support = lab["species_support"].fillna("")
    unl_genes = uni[yA.to_numpy() == 0]
    rows = []
    for sp_name in ("mouse", "fly", "worm", "yeast"):
        pos = lab.index[sp_support.str.contains(sp_name)]
        idx = pos.append(unl_genes)
        yy = pd.Series(np.r_[np.ones(len(pos)), np.zeros(len(unl_genes))], index=idx)
        for c in ["label_free_score", "ev_genomics", "ev_transcriptomics", "ev_epigenomics", "ev_proteomics"]:
            sc = ev.loc[idx, c]
            ok = sc.notna()
            yy_ok, sc_ok = yy[ok].to_numpy(), sc[ok].to_numpy()
            lo, hi = evaluate.bootstrap_auc(yy_ok, sc_ok, n=500)
            rows.append({"species": sp_name, "n_pos": int(yy_ok.sum()), "score": c,
                         "auroc": roc_auc_score(yy_ok, sc_ok), "ci_lo": lo, "ci_hi": hi})
    pd.DataFrame(rows).to_csv(RESULTS / "label_free_by_species.csv", index=False)

    # ----------------------------------------------------------- task A
    rwr = RWR(adjacency(X.index))
    seedA = {"rwr_longevity": yA.astype(bool)}
    resA = model.run_cv(X[PRIMARY], yA, rwr, seedA, groups=integrate.LAYERS, permute=True)
    metrics["task_a_hgb"] = model.summarise_folds(resA.folds)
    resA.folds.to_csv(RESULTS / "task_a_folds.csv", index=False)
    resA.importance.to_csv(RESULTS / "task_a_permutation_importance.csv", index=False)

    resA_lr = model.run_cv(X[PRIMARY], yA, rwr, seedA, model_fn=model.logreg)
    metrics["task_a_logreg"] = model.summarise_folds(resA_lr.folds)
    resA_net = model.run_cv(X[["net_log_degree"]], yA, rwr, seedA)
    metrics["task_a_network_only"] = model.summarise_folds(resA_net.folds)
    resA_cur = model.run_cv(X[PRIMARY + integrate.CURATED], yA, rwr, seedA)
    metrics["task_a_with_curated"] = model.summarise_folds(resA_cur.folds)
    # Sensitivity: original positional GWAS gene mapping instead of L2G fine-mapping.
    pos_feats = [c for c in PRIMARY if c not in integrate.LAYERS["genomics"]] + integrate.GENOMICS_POSITIONAL
    resA_pos = model.run_cv(X[pos_feats], yA, rwr, seedA)
    metrics["task_a_positional_gwas"] = model.summarise_folds(resA_pos.folds)

    ablation = []
    for layer, cols in integrate.LAYERS.items():
        keep = [c for c in PRIMARY if c not in cols]
        r = model.run_cv(X[keep], yA, None if layer == "interactome" else rwr,
                         {} if layer == "interactome" else seedA)
        only = model.run_cv(X[cols], yA, rwr if layer == "interactome" else None,
                            seedA if layer == "interactome" else {})
        ablation.append({"layer": layer,
                         "auroc_without": r.folds["auroc"].mean(), "auprc_without": r.folds["auprc"].mean(),
                         "auroc_only": only.folds["auroc"].mean(), "auprc_only": only.folds["auprc"].mean()})
    ablation = pd.DataFrame(ablation)
    ablation["delta_auroc_when_removed"] = ablation["auroc_without"] - metrics["task_a_hgb"]["auroc_mean"]
    ablation.to_csv(RESULTS / "task_a_layer_ablation.csv", index=False)

    # ----------------------------------------------------------- task B
    # Use regularised HGB for small-n Task B (default 300-tree HGB severely overfits at n~1,200).
    seedB = {"rwr_pro": yB.astype(bool), "rwr_anti": ~yB.astype(bool)}
    resB = model.run_cv(X[PRIMARY], yB, rwr, seedB, model_fn=model.hgb_regularised,
                        groups=integrate.LAYERS, permute=True)
    metrics["task_b_hgb"] = model.summarise_folds(resB.folds)
    resB.folds.to_csv(RESULTS / "task_b_folds.csv", index=False)
    resB.importance.to_csv(RESULTS / "task_b_permutation_importance.csv", index=False)
    resB_lr = model.run_cv(X[PRIMARY], yB, rwr, seedB, model_fn=model.logreg)
    metrics["task_b_logreg"] = model.summarise_folds(resB_lr.folds)

    # -------------------------------- cluster- & paralogue-held-out CV
    comm = communities(X.index)
    para = paralogue_groups(X.index)
    metrics["communities"] = {"n_communities_size_ge5": int((comm.value_counts() >= 5).sum()),
                              "largest": int(comm.value_counts().max()),
                              "n_paralogue_groups_size_ge2": int((para.value_counts() >= 2).sum()),
                              "largest_paralogue_group": int(para.value_counts().max())}
    omics_cols = [c for c in PRIMARY if c != "net_log_degree"]
    metrics["task_a_omics_only_gene_cv"] = model.summarise_folds(
        model.run_cv(X[omics_cols], yA, None, {}).folds)
    metrics["task_a_hgb_community_cv"] = model.summarise_folds(
        model.run_cv(X[PRIMARY], yA, rwr, seedA, cv_groups=comm).folds)
    metrics["task_a_omics_only_community_cv"] = model.summarise_folds(
        model.run_cv(X[omics_cols], yA, None, {}, cv_groups=comm).folds)
    metrics["task_a_hgb_paralogue_cv"] = model.summarise_folds(
        model.run_cv(X[PRIMARY], yA, rwr, seedA, cv_groups=para).folds)
    metrics["task_b_hgb_community_cv"] = model.summarise_folds(
        model.run_cv(X[PRIMARY], yB, rwr, seedB, model_fn=model.hgb_regularised, cv_groups=comm).folds)
    metrics["task_b_hgb_paralogue_cv"] = model.summarise_folds(
        model.run_cv(X[PRIMARY], yB, rwr, seedB, model_fn=model.hgb_regularised, cv_groups=para).folds)
    metrics["task_b_logreg_community_cv"] = model.summarise_folds(
        model.run_cv(X[PRIMARY], yB, rwr, seedB, model_fn=model.logreg, cv_groups=comm).folds)

    # ------------------------------------------------------- gene scores
    scoreA = pd.concat([resA.oof, resA.outside]).rename("p_longevity")
    scoreB = pd.concat([resB.oof, resB.outside]).rename("p_pro")
    scores = (pd.DataFrame(index=X.index).join(scoreA).join(scoreB)
              .join(lab[["label_any", "direction", "n_pro", "n_anti", "species_support", "conserved"]])
              .join(ev))
    scores["rank_longevity"] = scores["p_longevity"].rank(ascending=False, method="min").astype(int)
    scores["pct_longevity"] = scores["p_longevity"].rank(pct=True)

    # ------------------------------------- invertebrate -> mammal transfer test
    # Train only on labels from yeast/worm/fly; test on genes whose evidence includes mouse.
    mouse = lab.index[lab["species_support"].fillna("").str.contains("mouse")]
    rng = np.random.default_rng(model.SEED)
    unl = uni[yA.to_numpy() == 0]
    unl_test = pd.Index(rng.choice(unl, size=len(unl) // 5, replace=False))
    trainA = uni.difference(mouse).difference(unl_test)
    testA = uni.intersection(mouse).union(unl_test)
    pA = model.fit_predict(X[PRIMARY], yA, trainA, testA, rwr, seedA)
    yt = yA.loc[testA]
    trainB = dir_genes.difference(mouse)
    testB = dir_genes.intersection(mouse)
    pB = model.fit_predict(X[PRIMARY], yB, trainB, testB, rwr, seedB, model_fn=model.hgb_regularised)
    tr_rows = []
    for src in (["yeast"], ["worm"], ["fly"], ["worm", "fly"], ["yeast", "worm", "fly"]):
        src_genes = dir_genes[sp_support.loc[dir_genes].apply(lambda v, s=src: any(x in v for x in s))].difference(mouse)
        for use_net in (True, False):
            cols_tr = PRIMARY if use_net else omics_cols
            pp = model.fit_predict(X[cols_tr], yB, src_genes, testB, rwr if use_net else None,
                                   seedB if use_net else {}, model_fn=model.hgb_regularised)
            lo, hi = evaluate.bootstrap_auc(yB.loc[testB].to_numpy(), pp.to_numpy(), n=500)
            tr_rows.append({"source": "+".join(src), "network_features": use_net, "n_train": len(src_genes),
                            "train_frac_pro": yB.loc[src_genes].mean(), "mouse_auroc": roc_auc_score(yB.loc[testB], pp),
                            "ci_lo": lo, "ci_hi": hi})
    pd.DataFrame(tr_rows).to_csv(RESULTS / "direction_transfer_to_mouse.csv", index=False)
    metrics["transfer_invertebrate_to_mouse"] = {
        "task_a_auroc": roc_auc_score(yt, pA.loc[testA]), "task_a_n_mouse_pos": int(yt.sum()),
        "task_a_auroc_ci95": evaluate.bootstrap_auc(yt.to_numpy(), pA.loc[testA].to_numpy()),
        "task_b_auroc": roc_auc_score(yB.loc[testB], pB), "task_b_n": len(testB),
        "task_b_auroc_ci95": evaluate.bootstrap_auc(yB.loc[testB].to_numpy(), pB.to_numpy()),
    }

    # --------------------------------------------------------- candidates & external validation
    # Convergent evidence: conserved-mechanism prior (supervised model) x human ageing
    # multi-omics evidence (label-free). Rank product of the two percentiles.
    scores["pct_human_evidence"] = scores["label_free_score"].fillna(0).rank(pct=True)
    scores["convergence_score"] = np.sqrt(scores["pct_longevity"] * scores["pct_human_evidence"])

    vs = validation_sets()
    labelled = set(lab.index[lab["label_any"] == 1])
    ext = pd.concat([
        evaluate.external_validation(scores.loc[uni, "p_longevity"], labelled, vs).assign(score="integrated_model"),
        evaluate.external_validation(scores.loc[uni, "label_free_score"].fillna(0), labelled, vs).assign(score="label_free"),
        evaluate.external_validation(scores.loc[uni, "convergence_score"], labelled, vs).assign(score="convergence"),
    ])
    ext.to_csv(RESULTS / "external_validation.csv", index=False)

    # Family-level novelty: flag if ANY of a gene's HGNC groups has >= 2 other labelled
    # members AND >= 20% of other members labelled (check per group before deduplicating).
    gg = gene_groups()
    gg = gg.assign(lab=gg["gene"].isin(labelled))
    grp = gg.groupby("group").agg(n=("gene", "size"), n_lab=("lab", "sum"))
    gg = gg.join(grp, on="group")
    gg["n_lab_other"] = gg["n_lab"] - gg["lab"]
    gg["frac_lab_other"] = gg["n_lab_other"] / (gg["n"] - 1).clip(lower=1)
    gg["qualifies"] = (gg["n_lab_other"] >= 2) & (gg["frac_lab_other"] >= 0.2)
    fam = (gg.sort_values(["qualifies", "frac_lab_other", "n_lab_other"], ascending=False)
             .drop_duplicates("gene").set_index("gene"))
    scores = scores.join(fam[["group", "n_lab_other", "frac_lab_other", "qualifies"]]
                         .rename(columns={"group": "hgnc_group", "qualifies": "family_already_labelled"}))
    scores["family_already_labelled"] = scores["family_already_labelled"].fillna(False).astype(bool)
    scores.to_parquet(RESULTS / "gene_scores.parquet")

    # Exclude every gene in CellAge (including 'Unclear' effect) and significant LongevityMap.
    curated = X[integrate.CURATED_MEMBERSHIP].ne(0).any(axis=1)
    known = labelled | vs["genage_human_all"] | vs["gendr_dr_genes"] | set(X.index[curated])
    cand = scores[~scores.index.isin(known)].join(X[PRIMARY]).copy()
    prior_pro = yB.mean()
    cand["direction_lean"] = np.select(
        [cand["p_pro"] >= prior_pro + 0.15, cand["p_pro"] <= prior_pro - 0.15],
        ["pro-longevity", "anti-longevity"], "uncertain")
    cand["gtex_direction"] = np.select([cand["gtex_age_meta_z"] >= 3, cand["gtex_age_meta_z"] <= -3],
                                       ["up with age", "down with age"], "flat/NA")
    cand.sort_values("convergence_score", ascending=False).to_csv(RESULTS / "all_unlabelled_scored.csv.gz")

    model_top = cand.sort_values("p_longevity", ascending=False).head(100)
    conv = cand[(cand["n_layers_with_evidence"] >= 1) & ~cand["family_already_labelled"]]
    conv_top = conv.sort_values("convergence_score", ascending=False).head(100).copy()
    # Robustness: in how many of the 4 leave-one-evidence-layer-out rankings does it stay top 100?
    conv_top["robust_loo_top100"] = evaluate.leave_one_layer_out_topk(scores, conv.index).loc[conv_top.index]
    if not skip_pubmed:
        conv_top = conv_top.join(literature.pubmed_counts(list(conv_top.index)))
    conv_top.to_csv(RESULTS / "novel_candidates_convergent_top100.csv")
    model_top.to_csv(RESULTS / "novel_candidates_model_only_top100.csv")
    metrics["candidates"] = {
        "n_unlabelled_scored": len(cand), "direction_prior_pro": prior_pro,
        "model_only_top100_family_already_labelled": int(model_top["family_already_labelled"].sum()),
        "model_only_top100_direction": model_top["direction_lean"].value_counts().to_dict(),
        "convergent_top100_direction": conv_top["direction_lean"].value_counts().to_dict(),
        "convergent_top100_robust_all4": int((conv_top["robust_loo_top100"] == 4).sum()),
        "convergent_top100_robust_ge3": int((conv_top["robust_loo_top100"] >= 3).sum()),
    }

    # --------------------------------------------------------- enrichment
    # Test each candidate list against its own Reactome-annotated candidate pool with BH-FDR
    # across all tested pathways (never post-filtering k < 3 before multiple-testing adjustment).
    sets = evaluate.reactome_sets(X.index)
    enr = []
    conv_rank = conv.sort_values("convergence_score", ascending=False)
    pro_pool = conv_rank.query("direction_lean == 'pro-longevity'").index
    anti_pool = conv_rank.query("direction_lean == 'anti-longevity'").index
    gene_sets = {
        "model_only_top200": (set(cand.sort_values("p_longevity", ascending=False).index[:200]), cand.index),
        "convergent_top200": (set(conv_rank.index[:200]), conv_rank.index),
        "convergent_top200_pro_lean": (set(pro_pool[:200]), pro_pool),
        "convergent_top200_anti_lean": (set(anti_pool[:200]), anti_pool),
    }
    for name, (genes_hit, bg_pool) in gene_sets.items():
        e = evaluate.enrich(genes_hit, bg_pool, sets, restrict_to_annotated=True)
        if not e.empty:
            enr.append(e.assign(gene_set=name, n_hits=len(genes_hit)))
    if enr:
        pd.concat(enr).to_csv(RESULTS / "reactome_enrichment.csv", index=False)

    with open(RESULTS / "metrics.json", "w") as fh:
        json.dump(metrics, fh, indent=2, default=float)
    print(json.dumps({k: v for k, v in metrics.items() if k != "feature_coverage"}, indent=2, default=float))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-pubmed", action="store_true")
    ap.add_argument("--augment-labels", action="store_true",
                    help="add GenAge curation-audit worm genes to the labels; set LMO_RESULTS to keep outputs apart")
    args = ap.parse_args()
    if args.augment_labels and RESULTS.name == "results":
        raise SystemExit("--augment-labels would overwrite the baseline; run with LMO_RESULTS=results/augmented")
    main(args.skip_pubmed, args.augment_labels)
