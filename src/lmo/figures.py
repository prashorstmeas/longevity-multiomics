"""Static figures for the README / report (matplotlib, reference dataviz palette)."""

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from .paths import FIGURES, RESULTS  # noqa: E402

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
    fig.savefig(FIGURES / name, dpi=160)
    plt.close(fig)


def fig_species_gradient():
    d = pd.read_csv(RESULTS / "label_free_by_species.csv")
    d = d[d["score"] == "label_free_score"].set_index("species").loc[["yeast", "worm", "fly", "mouse"]]
    fig, ax = plt.subplots(figsize=(5.5, 3.2))
    y = range(len(d))
    ax.hlines(y, d["ci_lo"], d["ci_hi"], color=BLUE, lw=2)
    ax.plot(d["auroc"], y, "o", color=BLUE, ms=8, mec=SURFACE, mew=2)
    for i, (sp, r) in enumerate(d.iterrows()):
        ax.text(r["ci_hi"] + 0.005, i, f"{r['auroc']:.3f}  (n={r['n_pos']})", va="center", color=INK2, fontsize=9)
    ax.axvline(0.5, color=MUTED, lw=1, ls="--")
    ax.set_yticks(list(y), d.index)
    ax.set_xlim(0.44, 0.7)
    ax.set_xlabel("AUROC of label-free human ageing-omics score\n(species-supported longevity genes vs unlabelled)")
    ax.set_title("Human ageing evidence tracks evolutionary distance")
    ax.grid(axis="y", visible=False)
    _save(fig, "fig1_species_gradient.png")


def fig_cv_performance():
    m = json.load(open(RESULTS / "metrics.json"))
    rows = [
        ("Task A: full model", m["task_a_hgb"], m["task_a_hgb_community_cv"]),
        ("Task A: omics only (no network)", None, m["task_a_omics_only_community_cv"]),
        ("Task A: network only", m["task_a_network_only"], None),
        ("Task B: direction", m["task_b_hgb"], m["task_b_hgb_community_cv"]),
    ]
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    for i, (name, rnd, com) in enumerate(rows):
        for res, col, off, lab in ((rnd, BLUE, -0.12, "gene-level CV"), (com, ORANGE, 0.12, "community-held-out CV")):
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
              ncol=2, fontsize=8)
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
    fig, ax = plt.subplots(figsize=(6.2, 3.2))
    y = range(len(d))
    ax.hlines(y, d["ci_lo"], d["ci_hi"], color=AQUA, lw=2)
    ax.plot(d["mouse_auroc"], y, "o", color=AQUA, ms=8, mec=SURFACE, mew=2)
    ax.axvline(0.5, color=MUTED, lw=1, ls="--")
    ax.set_yticks(list(y), [f"{s} (n={n})" for s, n in zip(d["source"], d["n_train"])])
    ax.set_xlabel("AUROC (95% bootstrap CI): pro vs anti\nin held-out mouse-supported genes")
    ax.set_title("Direction transfer to mouse")
    ax.grid(axis="y", visible=False)
    _save(fig, "fig4_direction_transfer.png")


# Leads discussed in the README; labels are placed in the figure only if they are in the top N.
LEADS = ["RUNX2", "FIGN", "NCALD", "HIVEP3", "ZFPM2", "HSD17B12", "PLPP3"]


def fig_convergence(n_top: int = 40):
    s = pd.read_parquet(RESULTS / "gene_scores.parquet")
    top = pd.read_csv(RESULTS / "novel_candidates_convergent_top100.csv", index_col=0)
    clip = lambda v: v.clip(2e-4, 1 - 2e-4)  # noqa: E731
    s = s.assign(x=clip(s["pct_longevity"]), y=clip(s["pct_human_evidence"]))
    unl, lab = s[s["label_any"] == 0], s[s["label_any"] == 1]
    fig, ax = plt.subplots(figsize=(6.4, 6.0))
    ax.scatter(unl["x"], unl["y"], s=3, color=MUTED, alpha=0.25, lw=0, label="unlabelled genes")
    ax.scatter(lab["x"], lab["y"], s=6, color=BLUE, alpha=0.5, lw=0, label="GenAge model-organism orthologues")
    t = s.loc[top.index[:n_top]]
    ax.scatter(t["x"], t["y"], s=36, color=ORANGE, ec=SURFACE, lw=1.5,
               label=f"top {n_top} convergent novel candidates", zorder=3)
    # Label the README leads with a leader line, spreading labels down the right margin.
    leads = [g for g in LEADS if g in t.index]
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
    ax.set_xlabel("Conserved-mechanism prior (percentile of model score, logit scale)")
    ax.set_ylabel("Human ageing multi-omics evidence (percentile, logit scale)")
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
