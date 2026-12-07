"""Static figures for the README / report (matplotlib, reference dataviz palette)."""

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from .paths import FIGURES, RESULTS

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e0", "#fcfcfb"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "font.size": 10,
    "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
})


def _save(fig, name):
    fig.tight_layout()
    fig.savefig(FIGURES / name, dpi=160, bbox_inches="tight")
    plt.close(fig)


def fig_species_gradient():
    d = pd.read_csv(RESULTS / "label_free_by_species.csv")
    d = d[d["score"] == "label_free_score"].set_index("species").loc[["yeast", "worm", "fly", "mouse"]]
    fig, ax = plt.subplots(figsize=(5.5, 3.2))
    y = range(len(d))
    ax.hlines(y, d["ci_lo"], d["ci_hi"], color=BLUE, lw=2)
    ax.plot(d["auroc"], y, "o", color=BLUE, ms=8, mec=SURFACE, mew=2)
    for i, (_sp, r) in enumerate(d.iterrows()):
        ax.text(r["ci_hi"] + 0.005, i, f"{r['auroc']:.3f}  (n={r['n_pos']})", va="center", color=INK2, fontsize=9)
    ax.axvline(0.5, color=MUTED, lw=1, ls="--")
    ax.set_yticks(list(y), d.index)
    ax.set_xlim(0.44, 0.7)
    ax.set_xlabel("AUROC of label-free human ageing-omics score\n(species-supported longevity genes vs unlabelled)")
    ax.set_title("Human ageing evidence tracks evolutionary distance")
    ax.grid(axis="y", visible=False)
    _save(fig, "fig1_species_gradient.png")


def fig_cv_performance():
    m = json.loads((RESULTS / "metrics.json").read_text())
    rows = [
        ("Task A: full model", m["task_a_hgb"], m.get("task_a_hgb_paralogue_cv"), m["task_a_hgb_community_cv"]),
        ("Task A: omics only (no network)", m.get("task_a_omics_only_gene_cv"), None, m["task_a_omics_only_community_cv"]),
        ("Task A: network only", m["task_a_network_only"], None, None),
        ("Task B: direction (reg. HGB)", m["task_b_hgb"], m.get("task_b_hgb_paralogue_cv"), m["task_b_hgb_community_cv"]),
        ("Task B: direction (LogReg)", m["task_b_logreg"], None, m.get("task_b_logreg_community_cv")),
    ]
    fig, ax = plt.subplots(figsize=(6.8, 3.8))
    for i, (_name, rnd, para, com) in enumerate(rows):
        for res, col, off, lab in (
            (rnd, BLUE, -0.18, "gene-level CV"),
            (para, AQUA, 0.0, "paralogue-held-out CV"),
            (com, ORANGE, 0.18, "community-held-out CV"),
        ):
            if res is None:
                continue
            ax.errorbar(res["auroc_mean"], i + off, xerr=res["auroc_sd"], fmt="o", color=col, ms=7,
                        mec=SURFACE, mew=1.5, capsize=0, lw=2, label=lab)
    ax.axvline(0.5, color=MUTED, lw=1, ls="--")
    ax.set_yticks(range(len(rows)), [r[0] for r in rows])
    ax.invert_yaxis()
    ax.set_xlabel("AUROC (mean ± SD over 15 folds)")
    ax.set_title("Cross-validated performance")
    h, lab = ax.get_legend_handles_labels()
    uniq = dict(zip(lab, h))
    ax.legend(uniq.values(), uniq.keys(), frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.22),
              ncol=3, fontsize=8)
    ax.grid(axis="y", visible=False)
    _save(fig, "fig2_cv_performance.png")


def fig_importance():
    a = pd.read_csv(RESULTS / "task_a_permutation_importance.csv").groupby("layer")["auroc_drop"].agg(["mean", "std"])
    a = a.sort_values("mean")
    fig, ax = plt.subplots(figsize=(5.5, 3.0))
    ax.barh(a.index, a["mean"], xerr=a["std"], color=BLUE, height=0.55, error_kw={"ecolor": INK2, "lw": 1})
    for i, (v, sd) in enumerate(zip(a["mean"], a["std"].fillna(0))):
        ax.text(max(v, 0) + sd + 0.005, i, f"{v:.3f}", va="center", fontsize=9, color=INK2)
    ax.set_xlim(right=a["mean"].max() + a["std"].max() + 0.035)
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_xlabel("AUROC drop when layer is permuted (Task A)")
    ax.set_title("Which layers carry the signal")
    ax.grid(axis="y", visible=False)
    _save(fig, "fig3_layer_importance.png")


def fig_direction_transfer():
    d = pd.read_csv(RESULTS / "direction_transfer_to_mouse.csv")
    d = d[d["network_features"]].reset_index(drop=True)
    m = json.loads((RESULTS / "metrics.json").read_text())
    n_mouse = m["transfer_invertebrate_to_mouse"]["task_b_n"]
    fig, ax = plt.subplots(figsize=(6.4, 3.3))
    y = range(len(d))
    ax.hlines(y, d["ci_lo"], d["ci_hi"], color=AQUA, lw=2)
    ax.plot(d["mouse_auroc"], y, "o", color=AQUA, ms=8, mec=SURFACE, mew=2)
    for i, r in d.iterrows():
        ax.text(r["ci_hi"] + 0.012, i, f"{r['mouse_auroc']:.3f}", va="center", color=INK2, fontsize=9,
                bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 1.2})
    ax.axvline(0.5, color=MUTED, lw=1, ls="--")
    ax.set_xlim(min(0.3, d["ci_lo"].min() - 0.03), max(0.75, d["ci_hi"].max() + 0.09))
    ax.set_yticks(list(y), [f"{s} (n={n})" for s, n in zip(d["source"], d["n_train"])])
    ax.set_xlabel(f"AUROC (95% bootstrap CI): pro vs anti\nin held-out mouse-supported genes (n={n_mouse})")
    ax.set_title("Direction transfer to mouse")
    ax.grid(axis="y", visible=False)
    _save(fig, "fig4_direction_transfer.png")


def fig_convergence(n_top: int = 40):
    s = pd.read_parquet(RESULTS / "gene_scores.parquet")
    top = pd.read_csv(RESULTS / "novel_candidates_convergent_top100.csv", index_col=0)

    def clip(v: pd.Series) -> pd.Series:
        return v.clip(2e-4, 1 - 2e-4)

    s = s.assign(x=clip(s["pct_longevity"]), y=clip(s["pct_human_evidence"]))
    unl, lab = s[s["label_any"] == 0], s[s["label_any"] == 1]
    fig, ax = plt.subplots(figsize=(6.4, 6.0))
    ax.scatter(unl["x"], unl["y"], s=3, color=MUTED, alpha=0.25, lw=0, label="unlabelled genes")
    ax.scatter(lab["x"], lab["y"], s=6, color=BLUE, alpha=0.5, lw=0, label="GenAge model-organism orthologues")
    t = s.loc[top.index[:n_top]]
    ax.scatter(t["x"], t["y"], s=36, color=ORANGE, ec=SURFACE, lw=1.5,
               label=f"top {n_top} convergent novel candidates", zorder=3)
    # Label top robust unambiguous candidates down the right margin.
    amb = top.get("pubmed_symbol_ambiguous", pd.Series(False, index=top.index)).fillna(False)
    cand_top = top.iloc[:n_top]
    leads = list(cand_top.loc[~amb.loc[cand_top.index] & (cand_top["robust_loo_top100"] == 4)].index[:8])
    if len(leads) < 6:
        leads = list(cand_top.loc[~amb.loc[cand_top.index]].index[:8])
    leads = sorted(leads, key=lambda g: -t.at[g, "y"])
    for i, g in enumerate(leads):
        ax.annotate(g, (t.at[g, "x"], t.at[g, "y"]), xycoords="data",
                    xytext=(0.985, 0.97 - i * 0.07), textcoords="axes fraction", ha="right", va="center",
                    fontsize=8, color=INK,
                    arrowprops={"arrowstyle": "-", "color": INK2, "lw": 0.6, "shrinkA": 2, "shrinkB": 3})
    ax.set_xscale("logit")
    ax.set_yscale("logit")
    ax.set_xlim(0.3, 0.9998)
    ax.set_ylim(0.3, 0.9998)
    ticks, names = [0.5, 0.9, 0.99, 0.999], ["50th", "90th", "99th", "99.9th"]
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(matplotlib.ticker.FixedLocator(ticks))
        axis.set_major_formatter(matplotlib.ticker.FixedFormatter(names))
        axis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlabel("Conserved-mechanism prior (percentile of model score, logit scale; zoomed >30th)")
    ax.set_ylabel("Human ageing multi-omics evidence (percentile, logit scale; zoomed >30th)")
    ax.set_title("Convergent evidence for novel longevity genes")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=8, markerscale=2)
    _save(fig, "fig5_convergence.png")


def make_all():
    fig_species_gradient()
    fig_cv_performance()
    fig_importance()
    fig_direction_transfer()
    fig_convergence()


if __name__ == "__main__":
    make_all()
