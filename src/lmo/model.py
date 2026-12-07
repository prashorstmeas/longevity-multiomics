"""Supervised integration with fold-safe network propagation.

Task A  "longevity gene"  : labelled (any GenAge-model orthologue evidence) vs unlabelled,
                            within the conserved universe (genes that *could* have been labelled).
                            This is positive-unlabelled (PU) learning: unlabelled genes are mostly
                            untested, not confirmed negatives, so AUROC/AUPRC are lower bounds
                            and scores rank, rather than estimate, P(longevity gene).
Task B  "direction"       : pro- vs anti-longevity among labelled genes with a consistent direction.

Network propagation features (RWR from training seeds) are recomputed per outer fold.
Training genes get scores from an inner K-fold split so their own label never
seeds their own score; test genes get scores seeded by all training positives.
Every gene in the training universe receives an out-of-fold (OOF) prediction;
genes outside it are scored by the average of the fold models.
"""

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import (
    RepeatedStratifiedKFold,
    StratifiedGroupKFold,
    StratifiedKFold,
)
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .layers.interactome import RWR

SEED = 20261010


def hgb(class_weight: str | dict | None = None, *, max_iter: int = 300, max_leaf_nodes: int = 15,
        l2_regularization: float = 1.0) -> HistGradientBoostingClassifier:
    return HistGradientBoostingClassifier(learning_rate=0.05, max_iter=max_iter, max_leaf_nodes=max_leaf_nodes,
                                          min_samples_leaf=40, l2_regularization=l2_regularization,
                                          early_stopping=False, random_state=SEED,
                                          class_weight=class_weight)


def hgb_regularised(class_weight: str | dict | None = None) -> HistGradientBoostingClassifier:
    """Shallower, heavier-regularised HGB for small-sample tasks (Task B, n ~ 1,200)."""
    return hgb(class_weight=class_weight, max_iter=150, max_leaf_nodes=7, l2_regularization=5.0)


def logreg(class_weight: str | dict | None = None):
    return make_pipeline(SimpleImputer(strategy="median", add_indicator=True), StandardScaler(),
                         LogisticRegression(C=0.1, max_iter=2000, class_weight=class_weight))


@dataclass
class CVResult:
    oof: pd.Series                      # mean OOF score over repeats (training universe)
    outside: pd.Series                  # mean fold-model score for genes outside the universe
    folds: pd.DataFrame                 # per-fold metrics
    importance: pd.DataFrame = field(default_factory=pd.DataFrame)


def _propagation(rwr: RWR, genes: pd.Index, seeds: dict[str, set[str]], train: pd.Index,
                 inner_y: pd.Series, k_inner: int, rng: int,
                 cv_groups: pd.Series | None = None) -> pd.DataFrame:
    """RWR features: training genes via inner folds, everyone else from all training seeds.

    When cv_groups is given, inner folds hold out whole groups (communities) together
    so training RWR features match the outer group-held-out test regime.
    """
    pos = pd.Series(np.arange(len(genes)), index=genes)
    out = pd.DataFrame(index=genes)
    for name, seed_set in seeds.items():
        mask = np.zeros(len(genes), bool)
        mask[pos[list(seed_set)].to_numpy()] = True
        out[name] = rwr(mask)
    tr = train.to_numpy()
    y_tr = inner_y.loc[train].to_numpy()
    if cv_groups is None:
        inner_splits = StratifiedKFold(k_inner, shuffle=True, random_state=rng).split(tr, y_tr)
    else:
        g_tr = cv_groups.loc[train].to_numpy()
        inner_splits = StratifiedGroupKFold(k_inner, shuffle=True, random_state=rng).split(tr, y_tr, g_tr)
    for _, held in inner_splits:
        held_genes = tr[held]
        for name, seed_set in seeds.items():
            s = seed_set - set(held_genes)
            mask = np.zeros(len(genes), bool)
            mask[pos[list(s)].to_numpy()] = True
            # No rescaling: RWR normalises the restart vector, so scores are already
            # on the same per-unit-mass scale as the full-seed run used for test genes.
            out.loc[held_genes, name] = rwr(mask)[pos[held_genes].to_numpy()]
    return np.log10(out + 1e-3)


def run_cv(X: pd.DataFrame, y: pd.Series, rwr: RWR | None, seed_groups: dict[str, pd.Series],
           model_fn=hgb, n_splits: int = 5, n_repeats: int = 3, groups: dict[str, list[str]] | None = None,
           permute: bool = False, cv_groups: pd.Series | None = None) -> CVResult:
    """y: binary labels indexed by the training-universe genes (subset of X.index).

    seed_groups: name -> boolean Series over y.index marking which genes seed that
    propagation feature (only training-fold members are used).
    cv_groups: optional gene -> group id (e.g. network community). When given, whole
    groups are held out together (StratifiedGroupKFold, one split per repeat seed),
    so test genes never share a complex/module with training positives.
    """
    genes = X.index
    universe = y.index
    outside = genes.difference(universe)
    if cv_groups is None:
        splits = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats,
                                         random_state=SEED).split(universe, y)
    else:
        cv_g = cv_groups.loc[universe].to_numpy()
        splits = (sp for r in range(n_repeats) for sp in
                  StratifiedGroupKFold(n_splits, shuffle=True, random_state=SEED + r).split(universe, y, cv_g))
    oof = pd.DataFrame(index=universe, columns=range(n_repeats), dtype=float)
    out_scores, rows, imp_rows = [], [], []
    rng = np.random.default_rng(SEED)
    for f, (tr_i, te_i) in enumerate(splits):
        rep = f // n_splits
        train, test = universe[tr_i], universe[te_i]
        Xf = X
        if rwr is not None and seed_groups:
            seeds = {k: set(train[v.loc[train].to_numpy()]) for k, v in seed_groups.items()}
            prop = _propagation(rwr, genes, seeds, train, y, 5, SEED + f, cv_groups=cv_groups)
            Xf = X.join(prop)
        m = clone(model_fn()).fit(Xf.loc[train], y.loc[train])
        p = m.predict_proba(Xf.loc[test])[:, 1]
        oof.loc[test, rep] = p
        if len(outside):
            out_scores.append(pd.Series(m.predict_proba(Xf.loc[outside])[:, 1], index=outside))
        yt = y.loc[test]
        base_auc = roc_auc_score(yt, p)
        rows.append({"fold": f, "repeat": rep, "auroc": base_auc,
                     "auprc": average_precision_score(yt, p), "prevalence": yt.mean()})
        if permute and groups:
            cols_by_group = dict(groups)
            if rwr is not None and seed_groups:
                cols_by_group["interactome"] = cols_by_group.get("interactome", []) + list(seed_groups)
            for layer_name, cols in cols_by_group.items():
                cols = [c for c in cols if c in Xf.columns]
                drops = []
                for _ in range(3):
                    Xp = Xf.loc[test].copy()
                    perm = rng.permutation(len(Xp))
                    Xp[cols] = Xp[cols].to_numpy()[perm]
                    drops.append(base_auc - roc_auc_score(yt, m.predict_proba(Xp)[:, 1]))
                imp_rows.append({"fold": f, "layer": layer_name, "auroc_drop": float(np.mean(drops))})
    outside_mean = pd.concat(out_scores, axis=1).mean(axis=1) if out_scores else pd.Series(dtype=float)
    return CVResult(oof=oof.mean(axis=1), outside=outside_mean, folds=pd.DataFrame(rows),
                    importance=pd.DataFrame(imp_rows))


def summarise_folds(folds: pd.DataFrame) -> dict:
    out = {}
    for m in ("auroc", "auprc"):
        out[f"{m}_mean"] = folds[m].mean()
        out[f"{m}_sd"] = folds[m].std(ddof=1)
    out["prevalence"] = folds["prevalence"].mean()
    return out


def fit_predict(X: pd.DataFrame, y: pd.Series, train: pd.Index, predict: pd.Index, rwr: RWR | None,
                seed_groups: dict[str, pd.Series], model_fn=hgb) -> pd.Series:
    """Single train/predict split with fold-safe propagation (used for transfer tests)."""
    Xf = X
    if rwr is not None and seed_groups:
        seeds = {k: set(train[v.loc[train].to_numpy()]) for k, v in seed_groups.items()}
        Xf = X.join(_propagation(rwr, X.index, seeds, train, y, 5, SEED))
    m = clone(model_fn()).fit(Xf.loc[train], y.loc[train])
    return pd.Series(m.predict_proba(Xf.loc[predict])[:, 1], index=predict)
