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
        "gwas_longevity_max_mlogp", "gwas_ageing_max_mlogp", "gtex_age_meta_z", "palmer_age_signed",
        "senescence_signature_signed", "epi_chrono_n_cpgs", "epi_mortality_n_cpgs", "epi_causal_n_cpgs",
        "epi_n_probes_on_gene", "prot_age_z", "prot_measured", "prot_protage_member"])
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
