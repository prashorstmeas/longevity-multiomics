"""Interactome layer: STRING v12 functional network without text-mining.

Text-mining edges encode literature co-mention, which would let "already
studied in ageing" leak into a model meant to find unstudied genes. We rebuild
the combined score from the remaining channels with STRING's own scheme
(remove the per-channel prior, combine as independent probabilities, re-add the
prior) and keep edges >= MIN_SCORE.

Label-free node features: log degree.
Label-dependent features (random walk with restart from seed genes) are produced
by `rwr` and computed inside cross-validation folds in `model.py`.
"""

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..genes import map_symbols, universe
from ..paths import PROC, RAW

PRIOR = 0.041
CHANNELS = ["neighborhood", "fusion", "cooccurence", "coexpression", "experimental", "database"]
MIN_SCORE = 0.7


def _combined_without_textmining(d: pd.DataFrame) -> np.ndarray:
    no_prior = np.ones(len(d))
    for c in CHANNELS:
        s = d[c].to_numpy() / 1000.0
        s = np.clip((s - PRIOR) / (1 - PRIOR), 0, 1)
        no_prior *= 1 - s
    comb = 1 - no_prior
    return comb + PRIOR * (1 - comb)


def edges() -> pd.DataFrame:
    cache = PROC / "string_edges_notm.parquet"
    if cache.exists():
        return pd.read_parquet(cache)
    info = pd.read_csv(RAW / "string" / "9606.protein.info.v12.0.txt.gz", sep="\t",
                       usecols=[0, 1], names=["id", "name"], header=0)
    sym = dict(zip(info["id"], map_symbols(info["name"])))
    d = pd.read_csv(RAW / "string" / "9606.protein.links.detailed.v12.0.txt.gz", sep=" ")
    d["score"] = _combined_without_textmining(d)
    d = d[d["score"] >= MIN_SCORE]
    d = pd.DataFrame({"a": d["protein1"].map(sym), "b": d["protein2"].map(sym), "w": d["score"]}).dropna()
    d = d[d["a"] != d["b"]]
    key = np.where(d["a"] < d["b"], d["a"] + "|" + d["b"], d["b"] + "|" + d["a"])
    d = d.assign(key=key).sort_values("w", ascending=False).drop_duplicates("key").drop(columns="key")
    d.to_parquet(cache)
    return d


def adjacency(genes: pd.Index) -> sp.csr_matrix:
    e = edges()
    pos = pd.Series(np.arange(len(genes)), index=genes)
    e = e[e["a"].isin(pos.index) & e["b"].isin(pos.index)]
    i, j, w = pos[e["a"]].to_numpy(), pos[e["b"]].to_numpy(), e["w"].to_numpy()
    n = len(genes)
    return sp.coo_matrix((np.r_[w, w], (np.r_[i, j], np.r_[j, i])), shape=(n, n)).tocsr()


class RWR:
    """Random walk with restart on a symmetric-normalised adjacency (D^-1/2 A D^-1/2)."""

    def __init__(self, A: sp.csr_matrix, restart: float = 0.5, iters: int = 50):
        deg = np.asarray(A.sum(1)).ravel()
        inv = np.zeros_like(deg)
        inv[deg > 0] = 1 / np.sqrt(deg[deg > 0])
        self.W = sp.diags(inv) @ A @ sp.diags(inv)
        self.r, self.iters = restart, iters

    def __call__(self, seed_mask: np.ndarray) -> np.ndarray:
        p0 = seed_mask.astype(float)
        if p0.sum() == 0:
            return np.zeros_like(p0)
        p0 /= p0.sum()
        p = p0.copy()
        for _ in range(self.iters):
            p = (1 - self.r) * (self.W @ p) + self.r * p0
        return p * len(p)  # scale so a uniform distribution scores 1


def communities(genes: pd.Index, resolution: float = 1.0, seed: int = 1) -> pd.Series:
    """Louvain communities on the no-text-mining network; isolated genes get their own id."""
    import networkx as nx

    e = edges()
    e = e[e["a"].isin(genes) & e["b"].isin(genes)]
    G = nx.Graph()
    G.add_weighted_edges_from(e[["a", "b", "w"]].itertuples(index=False))
    comm = nx.community.louvain_communities(G, weight="weight", resolution=resolution, seed=seed)
    out = pd.Series(-1, index=genes, name="community")
    for i, c in enumerate(comm):
        out.loc[list(c)] = i
    iso = out[out == -1].index
    out.loc[iso] = np.arange(len(comm), len(comm) + len(iso))
    return out


def build() -> pd.DataFrame:
    genes = universe()
    A = adjacency(genes)
    deg = np.asarray((A > 0).sum(1)).ravel()
    return pd.DataFrame({"net_log_degree": np.log1p(deg)}, index=genes)
