"""Assemble the gene x feature matrix and a label-free evidence score."""

import pandas as pd

from .genes import universe
from .layers import (
    epigenomics,
    functional,
    genomics,
    interactome,
    proteomics,
    transcriptomics,
)
from .paths import PROC

# Feature columns per omics layer. The interactome layer additionally gets
# fold-specific propagation features inside model.py.
LAYERS: dict[str, list[str]] = {
    "genomics": ["gwas_longevity_weighted_mlogp", "gwas_longevity_l2g_max", "gwas_longevity_n_studies",
                 "gwas_ageing_weighted_mlogp", "gwas_ageing_l2g_max", "gwas_ageing_n_studies"],
    "transcriptomics": ["gtex_age_meta_z", "gtex_n_tissues_up", "gtex_n_tissues_down",
                        "gtex_n_tissues_expressed", "gtex_frac_tissues_age_assoc",
                        "palmer_age_signed", "senescence_signature_signed"],
    "epigenomics": ["epi_chrono_n_cpgs", "epi_mortality_n_cpgs", "epi_causal_n_cpgs",
                    "epi_damage_n_cpgs", "epi_adapt_n_cpgs", "epi_damage_minus_adapt",
                    "epi_n_probes_on_gene", "epi_ewas_age_n_cpgs", "epi_ewas_age_n_studies",
                    "epi_ewas_age_frac_hyper"],
    "proteomics": ["prot_age_z", "prot_measured", "prot_protage_member"],
    "constraint": ["constraint_loeuf", "constraint_pli", "constraint_mis_z"],
    "interactome": ["net_log_degree"],
}
# Original positional GWAS mapping, kept for a sensitivity comparison.
GENOMICS_POSITIONAL = ["gwaspos_longevity_max_mlogp", "gwaspos_longevity_n_studies",
                       "gwaspos_ageing_max_mlogp", "gwaspos_ageing_n_studies"]
CURATED = ["cur_cellage_effect", "cur_longevitymap_sig"]
CURATED_MEMBERSHIP = ["cur_in_cellage", "cur_longevitymap_sig"]


def _cached(name: str, fn):
    f = PROC / f"layer_{name}.parquet"
    if not f.exists():
        out = fn()
        out = out[0] if isinstance(out, tuple) else out
        out.to_parquet(f)
    return pd.read_parquet(f)


def feature_matrix() -> pd.DataFrame:
    parts = [
        _cached("genomics", genomics.build),
        _cached("transcriptomics", transcriptomics.build),
        _cached("epigenomics", epigenomics.build),
        _cached("proteomics", proteomics.build),
        _cached("constraint", functional.build),
        _cached("interactome", interactome.build),
        _cached("curated", functional.curated),
    ]
    X = pd.DataFrame(index=universe())
    for p in parts:
        X = X.join(p)
    X.index.name = "gene"
    return X


def _pct_nonzero(s: pd.Series) -> pd.Series:
    """Rank strictly positive entries on (0, 1]; zeros and NaNs score 0.0."""
    pos = s.where(s.notna() & (s > 0))
    return pos.rank(pct=True).fillna(0.0)


EVIDENCE_THRESHOLD = 0.75


def label_free_score(X: pd.DataFrame) -> pd.DataFrame:
    """Per-layer ageing evidence as within-hit percentiles, averaged across all four layers.

    - Genomics, transcriptomics and epigenomics rank strictly positive/significant ageing
      hits on (0, 1] and set non-hits to 0.0, preventing sparse-layer zero inflation from
      placing weak hits (e.g. L2G = 0.05) above the 90th percentile.
    - Epigenomics uses empirical-Bayes shrinkage (count / (n_probes + median_probes)) to
      dampen gene-length / probe-density bias without over-boosting 1-probe genes.
    - Proteomics ranks within SomaScan-measured proteins (|z| < 1.96 scores 0.0; unmeasured
      stays NaN for per-layer evaluation). When averaging across the four layers, unmeasured
      proteomics fills as 0.0 so measured-null proteins do not suffer a /4 vs /3 penalty.
    """
    ev = pd.DataFrame(index=X.index)
    ev["ev_genomics"] = _pct_nonzero(X[["gwas_longevity_weighted_mlogp", "gwas_ageing_weighted_mlogp"]].max(axis=1))
    if {"gtex_n_tissues_up", "gtex_n_tissues_down"}.issubset(X.columns):
        gtex_sig = X["gtex_age_meta_z"].abs().where((X["gtex_n_tissues_up"] + X["gtex_n_tissues_down"]) >= 1)
    else:
        gtex_sig = X["gtex_age_meta_z"].abs()
    tx = pd.concat([_pct_nonzero(gtex_sig),
                    _pct_nonzero(X["palmer_age_signed"].abs()),
                    _pct_nonzero(X["senescence_signature_signed"].abs())], axis=1)
    ev["ev_transcriptomics"] = tx.max(axis=1)
    epi_cols = [c for c in ("epi_chrono_n_cpgs", "epi_mortality_n_cpgs", "epi_causal_n_cpgs",
                            "epi_damage_n_cpgs", "epi_adapt_n_cpgs", "epi_ewas_age_n_cpgs") if c in X.columns]
    epi = X[epi_cols].sum(axis=1)
    pos_probes = X.loc[X["epi_n_probes_on_gene"] > 0, "epi_n_probes_on_gene"]
    prior_m = float(pos_probes.median()) if len(pos_probes) else 1.0
    ev["ev_epigenomics"] = _pct_nonzero(epi / (X["epi_n_probes_on_gene"].clip(lower=0) + prior_m))
    prot_z = X["prot_age_z"].abs().where(X["prot_measured"] == 1)
    ev["ev_proteomics"] = prot_z.rank(pct=True).where((prot_z >= 1.96) | prot_z.isna(), 0.0)
    ev_cols = ["ev_genomics", "ev_transcriptomics", "ev_epigenomics", "ev_proteomics"]
    ev["label_free_score"] = ev[ev_cols].fillna(0.0).mean(axis=1)
    ev["n_layers_with_evidence"] = (ev[ev_cols].fillna(0.0) >= EVIDENCE_THRESHOLD).sum(axis=1)
    return ev
