"""Assemble the gene x feature matrix and a label-free evidence score."""

import numpy as np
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


def _pct(s: pd.Series, fill: float | None = 0.0) -> pd.Series:
    r = s.rank(pct=True)
    if fill is not None:
        r = r.where(s.notna() & (s != 0), fill)
    return r


def label_free_score(X: pd.DataFrame) -> pd.DataFrame:
    """Per-layer ageing evidence as rank percentiles, averaged. Uses no labels.

    Genes without evidence in a count-type layer score 0 for that layer. Proteomics is
    ranked within proteins measured on the SomaScan platform (so the top decile is the
    top decile of measured proteins); measured proteins with |z| < 1.96 then score 0,
    and unmeasured genes skip the layer. ProtAge membership is not used here.
    """
    ev = pd.DataFrame(index=X.index)
    ev["ev_genomics"] = _pct(X[["gwas_longevity_weighted_mlogp", "gwas_ageing_weighted_mlogp"]].max(axis=1))
    tx = pd.concat([_pct(X["gtex_age_meta_z"].abs(), fill=None),
                    _pct(X["palmer_age_signed"].abs()),
                    _pct(X["senescence_signature_signed"].abs())], axis=1)
    ev["ev_transcriptomics"] = tx.fillna(0).max(axis=1)
    epi = X[["epi_chrono_n_cpgs", "epi_mortality_n_cpgs", "epi_causal_n_cpgs",
             "epi_ewas_age_n_cpgs"]].sum(axis=1)
    ev["ev_epigenomics"] = _pct(epi / np.sqrt(X["epi_n_probes_on_gene"].clip(lower=1)))
    prot_z = X["prot_age_z"].abs().where(X["prot_measured"] == 1)
    ev["ev_proteomics"] = _pct(prot_z, fill=None).where((prot_z >= 1.96) | prot_z.isna(), 0.0)
    ev["label_free_score"] = ev.mean(axis=1, skipna=True)
    ev["n_layers_with_evidence"] = (ev[["ev_genomics", "ev_transcriptomics", "ev_epigenomics",
                                        "ev_proteomics"]] >= 0.9).sum(axis=1)
    return ev
