import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from lmo.layers.interactome import RWR, _combined_without_textmining
from lmo.model import _propagation
from lmo.paths import RAW


def chain(n: int) -> sp.csr_matrix:
    i = np.arange(n - 1)
    return sp.coo_matrix((np.ones(2 * (n - 1)), (np.r_[i, i + 1], np.r_[i + 1, i])), shape=(n, n)).tocsr()


def test_rwr_decays_with_distance():
    p = RWR(chain(6))(np.array([1, 0, 0, 0, 0, 0], bool))
    assert np.all(np.diff(p) < 0)


def test_rwr_empty_seed_is_zero():
    assert RWR(chain(4))(np.zeros(4, bool)).sum() == 0


def test_propagation_never_seeds_a_training_gene_with_itself():
    # Isolated nodes: a gene's propagation score can only come from its own seed.
    n = 40
    genes = pd.Index([f"g{i}" for i in range(n)])
    rwr = RWR(sp.csr_matrix((n, n)))
    y = pd.Series([1] * 20 + [0] * 20, index=genes)
    train = genes[:30]
    seeds = {"s": set(train[y.loc[train].to_numpy() == 1])}
    out = _propagation(rwr, genes, seeds, train, y, 5, 0)
    floor = np.log10(1e-3)
    # Training positives must not see their own seed mass.
    assert np.allclose(out.loc[train[y.loc[train] == 1], "s"], floor)


def test_string_rescoring_matches_single_channel():
    d = pd.DataFrame({c: [0] for c in ["neighborhood", "fusion", "cooccurence", "coexpression",
                                       "database"]} | {"experimental": [900]})
    assert _combined_without_textmining(d)[0] == pytest.approx(0.9, abs=1e-6)


def test_propagation_respects_cv_groups():
    # 10 disconnected pairs (communities 0..9), each with 1 positive and 1 negative gene.
    # With cv_groups passed, inner folds hold out whole pairs, so the negative member of a
    # pair never receives RWR seed mass from its own pair's positive member.
    n = 20
    genes = pd.Index([f"g{i}" for i in range(n)])
    rows = np.arange(0, n, 2)
    cols = rows + 1
    A = sp.coo_matrix((np.ones(n), (np.r_[rows, cols], np.r_[cols, rows])), shape=(n, n)).tocsr()
    rwr = RWR(A)
    y = pd.Series([1 if i % 2 == 0 else 0 for i in range(n)], index=genes)
    cv_groups = pd.Series([i // 2 for i in range(n)], index=genes)
    seeds = {"s": set(genes[y.to_numpy() == 1])}
    out = _propagation(rwr, genes, seeds, genes, y, 5, 0, cv_groups=cv_groups)
    floor = np.log10(1e-3)
    assert np.allclose(out["s"], floor)


def test_label_free_proteomics_ranks_within_measured_and_ignores_protage():
    from lmo.integrate import label_free_score
    n = 21  # 20 measured proteins with |z| from 0 to 4, plus one unmeasured ProtAge member
    X = pd.DataFrame(0.0, index=[f"g{i}" for i in range(n)], columns=[
        "gwas_longevity_weighted_mlogp", "gwas_ageing_weighted_mlogp", "gtex_age_meta_z", "palmer_age_signed",
        "senescence_signature_signed", "epi_chrono_n_cpgs", "epi_mortality_n_cpgs", "epi_causal_n_cpgs",
        "epi_ewas_age_n_cpgs", "epi_n_probes_on_gene", "prot_age_z", "prot_measured", "prot_protage_member"])
    X["prot_age_z"] = np.r_[np.linspace(0, 4, 20), np.nan]
    X["prot_measured"] = [1] * 20 + [0]
    X["prot_protage_member"] = [0] * 20 + [1]
    ev = label_free_score(X)["ev_proteomics"]
    sig = X["prot_age_z"].abs() >= 1.96
    assert (ev[~sig & (X["prot_measured"] == 1)] == 0).all()
    # Significant proteins keep their within-platform percentile (rank / 20), not a genome-wide one.
    assert ev[sig].tolist() == pytest.approx([(i + 1) / 20 for i in range(20) if sig.iloc[i]])
    assert pd.isna(ev.iloc[-1])


def test_gwas_select_associations_preserves_parental_lifespan_exception():
    from lmo.layers.genomics import select_associations
    df = pd.DataFrame({
        "DISEASE/TRAIT": [
            "Parental lifespan",
            "Breast cancer survival",
            "Epigenetic age acceleration",
        ],
        "MAPPED_TRAIT": [
            "parental lifespan, heart failure",
            "survival, breast carcinoma",
            "biological age",
        ],
        "P-VALUE": [1e-10, 1e-12, 1e-9],
    })
    sel = select_associations(df)
    assert list(sel["DISEASE/TRAIT"]) == ["Parental lifespan", "Epigenetic age acceleration"]
    assert list(sel["family"]) == ["longevity", "ageing"]


@pytest.mark.skipif(not (RAW / "ortho" / "hgnc_complete_set.txt").exists(), reason="HGNC not downloaded")
def test_symbol_rescue():
    from lmo.genes import map_symbols, map_uniprot
    out = map_symbols(pd.Series(["TP53", "tp53", "NOT_A_GENE"]))
    assert out.iloc[0] == "TP53" and out.iloc[1] == "TP53" and pd.isna(out.iloc[2])
    u = map_uniprot(pd.Series(["P04637", "INVALID_UNIPROT"]))
    assert u.iloc[0] == "TP53" and pd.isna(u.iloc[1])


def test_gene_weighted_loci_uses_l2g_and_splits_positional_fallback(monkeypatch):
    from lmo.layers import genomics, opentargets

    def fake_l2g(ids):
        rows = [{"study": "GCST_COVERED", "locus": "L1", "variant": "rs1", "p": 1e-10,
                 "ensembl": "E1", "symbol": "SH2B3", "l2g": 0.9, "gene": "SH2B3"},
                {"study": "GCST_COVERED", "locus": "L1", "variant": "rs1", "p": 1e-10,
                 "ensembl": "E2", "symbol": "ATXN2", "l2g": 0.04, "gene": "ATXN2"}]
        cols = ["study", "locus", "variant", "p", "ensembl", "symbol", "l2g", "gene"]
        return pd.DataFrame([r for r in rows if r["study"] in ids], columns=cols)

    monkeypatch.setattr(opentargets, "l2g_table", fake_l2g)
    sel = pd.DataFrame({"family": ["longevity", "longevity"],
                        "STUDY ACCESSION": ["GCST_COVERED", "GCST_UNCOVERED"],
                        "MAPPED_GENE": ["SH2B3 - ATXN2", "TP53 - WRAP53"],
                        "P-VALUE": [1e-10, 1e-9]})
    loci = genomics.gene_weighted_loci(sel).set_index("gene")
    # Covered study: L2G only, sub-threshold gene dropped, positional genes ignored.
    assert loci.loc["SH2B3", "weight"] == pytest.approx(0.9) and loci.loc["SH2B3", "source"] == "l2g"
    assert "ATXN2" not in loci.index
    # Uncovered study: positional fallback, weight split across mapped genes.
    assert loci.loc["TP53", "weight"] == pytest.approx(0.5) and loci.loc["TP53", "source"] == "positional"


def test_leave_one_layer_out_topk_counts_layer_dependence():
    from lmo.evaluate import leave_one_layer_out_topk
    genes = pd.Index(["robust", "fragile", "g2", "g3"])
    s = pd.DataFrame({"pct_longevity": [0.9, 0.9, 0.5, 0.5],
                      "ev_genomics": [0.9, 0.0, 0.5, 0.5], "ev_transcriptomics": [0.9, 0.0, 0.5, 0.5],
                      "ev_epigenomics": [0.9, 1.0, 0.5, 0.5], "ev_proteomics": [np.nan] * 4}, index=genes)
    hits = leave_one_layer_out_topk(s, genes, k=1)
    # 'robust' wins whichever layer is dropped; 'fragile' never does.
    assert hits["robust"] == 4 and hits["fragile"] == 0


@pytest.mark.skipif(not (RAW / "worm" / "Caenorhabditis_elegans.gene_info.gz").exists(),
                    reason="worm gene_info not downloaded")
def test_audit_direction_and_evidence_rules():
    from lmo import audit
    rows = pd.DataFrame({
        "source_id": ["s"] * 6,
        "sequence_name": ["C06B3.4", "C06B3.4", "F11A5.12", "Y54G11A.5b", "", ""],
        "gene_name_as_printed": ["", "", "", "ctl-2", "daf-16", "ctl-1+ctl-2"],
        "combined_rnai": ["0", "0", "0", "0", "0", "1"],
        "significant_p05": ["1", "1", "1", "0", "1", "1"],
        "effect": ["shorten", "shorten", "extend", "ns", "shorten", "shorten"],
        "p_value": [0.01, 0.02, 0.0001, 0.3, 0.0001, 0.0001],
    })
    w = audit.worm_gene_summary(audit.resolve(rows)).set_index("worm_symbol")
    assert w.loc["stdh-1", "audit_direction"] == "pro" and w.loc["stdh-1", "evidence"] == "strong"  # 2 trials
    assert w.loc["stdh-2", "audit_direction"] == "anti" and w.loc["stdh-2", "evidence"] == "strong"  # p <= 0.001
    assert w.loc["ctl-2", "audit_direction"] == "ns"
    assert "daf-16" not in w.index  # control genes and combined RNAi are excluded


def test_model_factories_pass_class_weight():
    from lmo import model
    assert model.hgb().class_weight is None
    assert model.hgb(class_weight="balanced").class_weight == "balanced"
    assert model.logreg(class_weight="balanced")[-1].class_weight == "balanced"


def test_coloc_direction_rule():
    from lmo import coloc
    col = pd.DataFrame({
        "gene": ["G"] * 5, "gwas_study": ["longev", "frail", "frail", "frail", "frail"],
        "qtl_type": ["eqtl", "eqtl", "eqtl", "sqtl", "eqtl"],
        "h4": [0.9, 0.9, 0.9, 0.95, 0.5], "beta_ratio_sign": [1, 1, 0, 1, -1],
    })
    out = coloc.call_direction(col, {"longev": +1, "frail": -1})
    # Longevity-raising allele raises G -> pro; frailty-raising allele raises G -> anti.
    assert out["direction"].tolist()[:2] == ["pro", "anti"]
    # Mixed sign, splicing QTL and weak H4 are not used for direction.
    assert out["usable_for_direction"].tolist() == [True, True, False, False, False]
