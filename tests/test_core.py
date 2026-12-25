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
    out = map_symbols(pd.Series(["TP53", "tp53", "NOT_A_GENE", "NA", "NAN", np.nan, None, "GCOM1", "HLA-H", "MPP6"]))
    assert out.iloc[0] == "TP53" and out.iloc[1] == "TP53" and pd.isna(out.iloc[2])
    # Sentinel strings and missing values must never map to XK ("NA") or SCN11A ("NaN").
    assert out.iloc[3:7].isna().all()
    # Approved non-coding/readthrough symbols must not collide onto protein-coding aliases.
    assert pd.isna(out.iloc[7]) and pd.isna(out.iloc[8])
    # Formal HGNC previous symbols take priority over informal aliases.
    assert out.iloc[9] == "PALS2"
    u = map_uniprot(pd.Series(["P04637", "INVALID_UNIPROT", "INVALID;P04637"]))
    assert u.iloc[0] == "TP53" and pd.isna(u.iloc[1]) and u.iloc[2] == "TP53"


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
    monkeypatch.setattr(genomics, "map_symbols", lambda s: pd.Series(s, index=s.index))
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
        "gene": ["G"] * 7, "gwas_study": ["longev", "frail", "frail", "frail", "frail", "frail", "frail"],
        "qtl_type": ["eqtl", "eqtl", "eqtl", "sqtl", "eqtl", "eqtl", "eqtl"],
        "qtl_study_id": ["GTEx_ge_blood", "GTEx_ge_liver", "GTEx_ge_brain", "GTEx_sqtl", "GTEx_ge_skin",
                         "GTEx_tx_liver", "GTEx_exon_liver"],
        "h4": [0.9, 0.9, 0.9, 0.95, 0.5, 0.95, 0.95], "beta_ratio_sign": [1, 1, 0, 1, -1, 1, -1],
    })
    out = coloc.call_direction(col, {"longev": +1, "frail": -1})
    # Longevity-raising allele raises G -> pro; frailty-raising allele raises G -> anti.
    assert out["direction"].tolist()[:2] == ["pro", "anti"]
    # Mixed sign, splicing QTL, weak H4, isoform (_tx_) and exon (_exon_) QTLs are excluded.
    assert out["usable_for_direction"].tolist() == [True, True, False, False, False, False, False]


def test_gnomad_rank_prioritises_mane_select_booleans():
    from lmo.layers.functional import _rank_gnomad
    df = pd.DataFrame({
        "gene": ["G1", "G1", "G2", "G2"],
        "transcript": ["NM_0001", "ENST0001", "ENST0002", "ENST0003"],
        "canonical": [False, True, True, False],
        "mane_select": [False, True, True, False],
        "lof.oe_ci.upper": [1.8, 0.25, np.nan, 0.9],
        "lof.pLI": [0.01, 0.99, np.nan, 0.1],
        "mis.z_score": [0.1, 3.2, 2.5, 0.5],
    })
    ranked = _rank_gnomad(df).drop_duplicates("gene").set_index("gene")
    assert ranked.loc["G1", "transcript"] == "ENST0001"
    assert ranked.loc["G1", "lof.oe_ci.upper"] == pytest.approx(0.25)
    # MANE Select transcript with valid mis_z is retained even if LOEUF is NaN.
    assert ranked.loc["G2", "transcript"] == "ENST0002"
    assert ranked.loc["G2", "mis.z_score"] == pytest.approx(2.5)


def test_label_free_no_somascan_null_penalty_and_within_hit_gwas():
    from lmo.integrate import label_free_score
    X = pd.DataFrame({
        "gwas_longevity_weighted_mlogp": [0.0, 0.0, 0.5, 10.0],
        "gwas_ageing_weighted_mlogp": [0.0, 0.0, 0.0, 0.0],
        "gtex_age_meta_z": [4.0, 4.0, 0.0, 0.0],
        "gtex_n_tissues_up": [2, 2, 0, 0],
        "gtex_n_tissues_down": [0, 0, 0, 0],
        "palmer_age_signed": [np.nan] * 4,
        "senescence_signature_signed": [np.nan] * 4,
        "epi_chrono_n_cpgs": [0, 0, 0, 0],
        "epi_mortality_n_cpgs": [0, 0, 0, 0],
        "epi_causal_n_cpgs": [0, 0, 0, 0],
        "epi_damage_n_cpgs": [0, 0, 0, 0],
        "epi_adapt_n_cpgs": [0, 0, 0, 0],
        "epi_ewas_age_n_cpgs": [0, 0, 0, 0],
        "epi_n_probes_on_gene": [20, 20, 20, 20],
        "prot_age_z": [np.nan, 0.5, np.nan, np.nan],
        "prot_measured": [0, 1, 0, 0],
        "prot_protage_member": [0, 0, 0, 0],
    }, index=["unmeasured", "measured_null", "weak_gwas", "strong_gwas"])
    ev = label_free_score(X)
    # Measured-null SomaScan protein gets the exact same label_free_score as an unmeasured twin.
    assert ev.loc["measured_null", "label_free_score"] == pytest.approx(ev.loc["unmeasured", "label_free_score"])
    # Weakest GWAS hit ranks at 0.5 (within 2 hits), not >= 0.90 from zero inflation.
    assert ev.loc["weak_gwas", "ev_genomics"] == pytest.approx(0.5)
    assert ev.loc["strong_gwas", "ev_genomics"] == pytest.approx(1.0)


def test_run_cv_with_cv_groups_and_permute_does_not_crash():
    from lmo import model
    rng = np.random.default_rng(0)
    n = 60
    genes = pd.Index([f"g{i}" for i in range(n)])
    X = pd.DataFrame({"f1": rng.normal(size=n), "f2": rng.normal(size=n)}, index=genes)
    y = pd.Series([1 if i % 2 == 0 else 0 for i in range(n)], index=genes)
    cv_groups = pd.Series([i // 6 for i in range(n)], index=genes)
    res = model.run_cv(X, y, None, {}, model_fn=model.logreg, n_splits=3, n_repeats=2,
                       groups={"layer1": ["f1"], "layer2": ["f2"]}, permute=True, cv_groups=cv_groups)
    assert len(res.folds) == 6
    assert len(res.importance) == 12


def test_reactome_enrich_adjusts_bh_over_all_pathways():
    from lmo.evaluate import enrich
    universe = pd.Index([f"g{i}" for i in range(200)])
    # 100 pathways: 1 hits 3/10 genes, 99 hit 0 genes. BH must divide by 100, not 1.
    sets = {"P0": ("hit", {f"g{i}" for i in range(10)})}
    for k in range(1, 100):
        sets[f"P{k}"] = (f"null{k}", {f"g{10 + (k % 18) * 10 + j}" for j in range(10)})
    hits = {"g0", "g1", "g2", "g150", "g151"}
    d = enrich(hits, universe, sets, min_overlap=3, restrict_to_annotated=True)
    assert len(d) == 1
    assert d["q"].iloc[0] == pytest.approx(min(1.0, d["p"].iloc[0] * 100), rel=1e-6)


def test_coloc_usable_orientation_strict_and_palindromic_filter(monkeypatch):
    from lmo import coloc
    tab = pd.DataFrame({
        "study": ["S_conf", "S_inh", "S_unv", "S_mix", "S_con", "S_none"],
        "expected_orientation": [1, -1, 1, 1, 1, np.nan],
        "status": ["confirmed", "inherited from sibling factors", "unverified (definition only)",
                   "mixed", "contradicted", "no rule"],
    })
    strict = coloc.usable_orientation(tab)
    assert strict == {"S_conf": 1, "S_inh": -1}
    assert coloc.ANCHORS["rs1051730"][0] == "A"
    # Palindromic A/T SNP must be skipped by exposure_orientation.
    monkeypatch.setattr(coloc, "fetch_credible_set", lambda _sl: {
        "variant": {"id": "1_1000_A_T", "referenceAllele": "A", "alternateAllele": "T"}, "beta": 0.2
    })
    alleles = pd.DataFrame({"harmful_allele": ["T"], "exposure": ["Body mass index"]}, index=["rs999999"])
    study = {"credible_sets": [{"studyLocusId": "L1", "variant": {"rsIds": ["rs999999"]}}]}
    assert coloc.exposure_orientation("S1", study, alleles) == []


@pytest.mark.skipif(not (RAW / "worm" / "Caenorhabditis_elegans.gene_info.gz").exists(),
                    reason="worm gene_info not downloaded")
def test_audit_genage_worm_matches_dic1_nuo3_zc132_and_nuc1():
    from lmo import audit
    gw = audit.genage_worm().set_index("symbol")
    assert gw.loc["dic-1", "wbgene"] == "WBGene00000994"
    assert gw.loc["nuo-3", "wbgene"] == "WBGene00013308"
    assert gw.loc["ZC132.3", "wbgene"] == "WBGene00022522"
    rows = pd.DataFrame({"sequence_name": [""], "gene_name_as_printed": ["nuc-1 endonuclease"]})
    res = audit.resolve(rows)
    assert res["worm_symbol"].iloc[0] == "nuc-1"


def test_literature_never_leaks_negative_sentinel(monkeypatch, tmp_path):
    from lmo import literature
    monkeypatch.setattr(literature, "PROC", tmp_path)
    monkeypatch.setattr(literature, "_count", lambda _q: -1)
    monkeypatch.setattr(literature.time, "sleep", lambda _s: None)
    out = literature.pubmed_counts(["FAKEGENE"])
    assert out.loc["FAKEGENE"].isna().all()


def test_annotate_zero_hit_not_ambiguous():
    import importlib.util
    from pathlib import Path
    spec = importlib.util.spec_from_file_location("annotate_candidates",
                                                  Path(__file__).resolve().parents[1] / "scripts" / "annotate_candidates.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    cand = pd.DataFrame({"pubmed_gene": [0, 100, 100], "pubmed_gene_context": [0, 5, 80]},
                        index=["ZERO_HIT", "AMBIG", "CLEAR"])
    loci = pd.DataFrame(columns=["gene", "study", "weight", "mlogp", "p", "source"])
    out = mod.annotate(cand, loci, pd.Series(dtype=str))
    assert not out.loc["ZERO_HIT", "pubmed_symbol_ambiguous"]
    assert out.loc["AMBIG", "pubmed_symbol_ambiguous"]
    assert not out.loc["CLEAR", "pubmed_symbol_ambiguous"]


def test_labels_normalise_model_key_rescues_mouse_fly_and_greek():
    from lmo.labels import _normalise_model_key
    o_keys = {"mouse|bmal1", "fly|sirt1", "fly|14-3-3\u03b5"}
    assert _normalise_model_key("mouse", "Arntl", None, o_keys) == "mouse|bmal1"
    assert _normalise_model_key("fly", "Sir2", None, o_keys) == "fly|sirt1"
    assert _normalise_model_key("fly", "14-3-3epsilon", None, o_keys) == "fly|14-3-3\u03b5"
