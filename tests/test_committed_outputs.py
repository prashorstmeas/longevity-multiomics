"""Integrity checks for committed pipeline results and publication figures.

Runs in CI without downloading the 2.3 GB raw input datasets, ensuring committed
JSON/CSV/figure artefacts remain valid RFC-8259 JSON and structurally consistent.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"


def _load_strict_json(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8")

    def _reject_nonstandard(constant: str) -> None:
        raise ValueError(f"Non-RFC-8259 JSON constant {constant!r} in {path}")

    return json.loads(raw, parse_constant=_reject_nonstandard)


def test_committed_json_files_are_strict_rfc8259():
    json_files = [
        RESULTS / "metrics.json",
        RESULTS / "genage_audit_summary.json",
        RESULTS / "augmented" / "comparison.json",
    ]
    for path in json_files:
        assert path.exists(), f"Missing committed JSON output: {path}"
        data = _load_strict_json(path)
        assert isinstance(data, dict) and data


def test_metrics_and_top100_candidates_consistency():
    metrics = _load_strict_json(RESULTS / "metrics.json")
    assert metrics["labels"]["conserved_universe"] == 17849
    assert metrics["labels"]["human_genes_labelled"] == 1281
    assert 0.70 < metrics["task_a_hgb"]["auroc_mean"] < 0.85
    assert 0.65 < metrics["task_a_hgb_community_cv"]["auroc_mean"] < 0.80
    assert 0.68 < metrics["task_a_hgb_paralogue_cv"]["auroc_mean"] < 0.80

    top100 = pd.read_csv(RESULTS / "novel_candidates_convergent_top100.csv")
    assert len(top100) == 100
    assert top100["gene"].is_unique
    assert (top100["label_any"] == 0).all()
    assert (top100["robust_loo_top100"] == 4).sum() == metrics["candidates"]["convergent_top100_robust_all4"]
    assert (top100["robust_loo_top100"] >= 3).sum() == metrics["candidates"]["convergent_top100_robust_ge3"]
    assert not top100["family_already_labelled"].any()


def test_publication_figures_present_and_nonempty():
    expected = [
        "fig1_species_gradient.png",
        "fig2_cv_performance.png",
        "fig3_layer_importance.png",
        "fig4_direction_transfer.png",
        "fig5_convergence.png",
    ]
    for name in expected:
        fp = FIGURES / name
        assert fp.exists(), f"Missing committed figure: {fp}"
        assert fp.stat().st_size > 10_000, f"Figure unexpectedly small: {fp}"


def test_v11_lead_dossiers_match_top100():
    dossiers = pd.read_csv(RESULTS / "lead_dossiers_v1.1.csv")
    top100 = pd.read_csv(RESULTS / "novel_candidates_convergent_top100.csv")
    assert len(dossiers) == 7
    assert dossiers["gene"].is_unique
    assert set(dossiers["gene"]).issubset(set(top100["gene"]))
    assert dossiers["ensembl_id"].str.startswith("ENSG").all()
    assert not dossiers[["gene", "ensembl_id", "alliance_orthologues", "audit_summary"]].isna().any().any()
