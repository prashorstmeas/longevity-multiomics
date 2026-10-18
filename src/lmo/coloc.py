"""eQTL/pQTL colocalisation direction evidence for lead genes (Open Targets Platform).

At a GWAS credible set that colocalises with a QTL for gene G, Open Targets reports
`betaRatioSignAverage` = sign(beta_GWAS / beta_QTL) averaged over colocalising variants
(+1: the allele that raises the trait raises G's expression/abundance; -1: lowers it;
0: mixed or missing). Combined with the trait's orientation (+1 if higher = better
ageing outcome, -1 if higher = worse) this gives a direction hypothesis:

    sign(betaRatio) * orientation = +1  ->  higher G is beneficial  ->  "pro-longevity"
                                    -1  ->  lower G is beneficial   ->  "anti-longevity"

Orientation is the fragile part (Cox models can code death, factor scores can be flipped),
so each study's orientation is checked empirically where possible: anchor variants with a
well-established harmful allele (APOE e4, FTO BMI-raising, CHRNA5 smoking, LPA, 9p21 CAD
risk, MC1R red-hair/photo-ageing) should push the trait in the "worse" direction.
Only eQTL, single-cell eQTL and pQTL colocalisations are used for direction; splicing and
transcript-usage QTLs do not say whether more of the gene product is better.

Responses are cached under data/raw/opentargets/coloc/. Only public study-locus IDs are sent.
"""

import json
import re

import numpy as np
import pandas as pd

from .layers.opentargets import _post
from .paths import RAW

CACHE = RAW / "opentargets" / "coloc"
DIRECTION_QTL_TYPES = {"eqtl", "sceqtl", "pqtl", "scpqtl"}
H4_MIN = 0.8

# Harmful allele per anchor variant (dbSNP ID -> allele that worsens ageing outcomes).
ANCHORS = {
    "rs429358": ("C", "APOE e4"), "rs7412": ("C", "APOE non-e2 (T = protective e2)"),
    "rs769449": ("A", "APOE e4 tag (A in strong LD with e4)"),
    "rs1421085": ("C", "FTO BMI-raising"), "rs1558902": ("A", "FTO BMI-raising"),
    "rs9939609": ("A", "FTO BMI-raising"), "rs17817449": ("G", "FTO BMI-raising"),
    "rs8050136": ("A", "FTO BMI-raising"), "rs3751812": ("T", "FTO BMI-raising"),
    "rs16969968": ("A", "CHRNA5 heavier smoking"), "rs1051730": ("T", "CHRNA3 heavier smoking"),
    "rs8034191": ("C", "CHRNA5 heavier smoking"),
    "rs10455872": ("G", "LPA raises Lp(a)"), "rs3798220": ("C", "LPA raises Lp(a)"),
    "rs1333049": ("C", "9p21 CAD risk"), "rs10757278": ("G", "9p21 CAD risk"), "rs4977574": ("G", "9p21 CAD risk"),
    "rs1805007": ("T", "MC1R R151C red hair"), "rs1805008": ("T", "MC1R R160W red hair"),
    "rs1805009": ("C", "MC1R D294H red hair"),
}

# Expected orientation from the trait definition (+1 higher = better). Checked against anchors.
ORIENTATION_RULES = [
    (r"longevity|lifespan|life span|attained age|age at death|healthspan|survival", +1),
    (r"frailty", -1),
    (r"biological age|phenoage|grimage|age acceleration|aging rate|ageing rate", -1),
    (r"youthful appearance", +1),
    (r"wrinkle|skin aging|skin ageing", -1),
]

CS_QUERY = """query($id: String!, $index: Int!) {
  credibleSet(studyLocusId: $id) {
    studyLocusId studyId beta
    variant { id rsIds referenceAllele alternateAllele }
    study { traitFromSource }
    colocalisation(studyTypes: [eqtl, pqtl, sceqtl, scpqtl, sqtl, tuqtl], page: {index: $index, size: 100}) {
      count
      rows {
        colocalisationMethod h3 h4 clpp betaRatioSignAverage numberColocalisingVariants
        otherStudyLocus { studyLocusId beta study { id studyType projectId condition
          target { id approvedSymbol } biosample { biosampleName } } }
      }
    }
  }
}"""


def fetch_credible_set(study_locus_id: str) -> dict:
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{study_locus_id}.json"
    if f.exists():
        return json.loads(f.read_text())
    rows, index, head = [], 0, None
    while True:
        cs = _post(CS_QUERY, {"id": study_locus_id, "index": index})["credibleSet"]
        head = {k: cs[k] for k in ("studyLocusId", "studyId", "beta", "variant", "study")}
        rows += cs["colocalisation"]["rows"]
        index += 1
        if index * 100 >= cs["colocalisation"]["count"]:
            break
    out = {**head, "colocalisation": rows}
    f.write_text(json.dumps(out))
    return out


def expected_orientation(trait: str) -> int | None:
    for pat, o in ORIENTATION_RULES:
        if re.search(pat, trait, re.I):
            return o
    return None


def anchor_orientation(study_id: str, cached_study: dict) -> list[dict]:
    """Empirical orientation from anchor variants present as credible-set leads in a study."""
    out = []
    for cs in cached_study["credible_sets"]:
        rs = set((cs.get("variant") or {}).get("rsIds") or [])
        for r in rs & set(ANCHORS):
            d = fetch_credible_set(cs["studyLocusId"])
            v, beta = d["variant"], d["beta"]
            harmful, label = ANCHORS[r]
            if beta is None or harmful not in (v["referenceAllele"], v["alternateAllele"]):
                continue
            # Open Targets betas are for the alternate allele.
            beta_harmful = beta if v["alternateAllele"] == harmful else -beta
            out.append({"study": study_id, "anchor": r, "anchor_label": label, "variant": v["id"],
                        "beta_harmful_allele": beta_harmful,
                        "implied_orientation": -int(np.sign(beta_harmful))})
    return out


def lead_colocalisations(genes: list[str], studies: dict[str, dict], min_l2g: float = 0.2) -> pd.DataFrame:
    """One row per (lead gene, GWAS locus, colocalising QTL for that same gene)."""
    rows = []
    for sid, st in studies.items():
        for cs in st["credible_sets"]:
            for p in cs["l2GPredictions"]["rows"]:
                g = p["target"]["approvedSymbol"]
                if g not in genes or p["score"] < min_l2g:
                    continue
                d = fetch_credible_set(cs["studyLocusId"])
                for c in d["colocalisation"]:
                    o = c["otherStudyLocus"] or {}
                    s = o.get("study") or {}
                    if ((s.get("target") or {}).get("approvedSymbol")) != g:
                        continue
                    rows.append({
                        "gene": g, "l2g": p["score"], "gwas_study": sid, "trait": st["traitFromSource"],
                        "study_locus": cs["studyLocusId"], "lead_variant": (d["variant"] or {}).get("id"),
                        "gwas_beta": d["beta"], "qtl_type": s.get("studyType"), "qtl_project": s.get("projectId"),
                        "tissue": (s.get("biosample") or {}).get("biosampleName"), "condition": s.get("condition"),
                        "method": c["colocalisationMethod"], "h4": c["h4"], "clpp": c["clpp"],
                        "beta_ratio_sign": c["betaRatioSignAverage"], "qtl_beta": o.get("beta"),
                    })
    return pd.DataFrame(rows)


def call_direction(col: pd.DataFrame, orientation: dict[str, int]) -> pd.DataFrame:
    """Add the per-colocalisation direction call; only strong, signed expression/protein QTLs count."""
    col = col.copy()
    col["orientation"] = col["gwas_study"].map(orientation)
    usable = (col["qtl_type"].isin(DIRECTION_QTL_TYPES) & (col["h4"] >= H4_MIN)
              & col["beta_ratio_sign"].notna() & (col["beta_ratio_sign"] != 0) & col["orientation"].notna())
    col["usable_for_direction"] = usable
    s = np.sign(col["beta_ratio_sign"].fillna(0)) * col["orientation"].fillna(0)
    col["direction"] = np.where(usable, np.where(s > 0, "pro", "anti"), "")
    return col


def summarise(col: pd.DataFrame) -> pd.DataFrame:
    def one(d: pd.DataFrame) -> pd.Series:
        u = d[d["usable_for_direction"]]
        n_pro, n_anti = int((u["direction"] == "pro").sum()), int((u["direction"] == "anti").sum())
        n = n_pro + n_anti
        call = "none" if n == 0 else ("pro" if n_pro / n >= 0.8 else "anti" if n_anti / n >= 0.8 else "mixed")
        return pd.Series({
            "loci": d["study_locus"].nunique(), "colocs_all_qtl": len(d),
            "colocs_strong_expr": int((d["qtl_type"].isin(DIRECTION_QTL_TYPES) & (d["h4"] >= H4_MIN)).sum()),
            "colocs_signed": n, "n_pro": n_pro, "n_anti": n_anti,
            "tissues_signed": u["tissue"].nunique(), "projects_signed": u["qtl_project"].nunique(),
            "coloc_direction": call,
            "traits": "; ".join(sorted(u["trait"].unique())),
        })
    return col.groupby("gene").apply(one, include_groups=False)


# Exposures with well-established causal direction on frailty and lifespan (Mendelian
# randomisation): higher BMI worsens both; more education improves both.
EXPOSURES = {"Body mass index": -1, "Educational attainment (years of education)": +1,
             "Educational attainment": +1}
# Case-control diseases: the risk allele (OR > 1) is harmful for lifespan and frailty.
DISEASES = {"Coronary artery disease", "Type 2 diabetes"}
# APOE e4 lowers BMI but shortens life, so exposure anchors are not used in this region.
APOE_REGION = ("19", 44_400_000, 45_400_000)


def exposure_alleles() -> pd.DataFrame:
    """rsID -> exposure-raising allele from genome-wide significant GWAS Catalog rows."""
    import io
    import zipfile

    cols = ["DISEASE/TRAIT", "STRONGEST SNP-RISK ALLELE", "P-VALUE", "95% CI (TEXT)", "OR or BETA"]
    with zipfile.ZipFile(RAW / "gwas" / "gwas_catalog_associations.zip") as z:
        df = pd.concat([pd.read_csv(io.BytesIO(z.read(n)), sep="\t", dtype=str, usecols=cols)
                        for n in z.namelist() if n.endswith(".tsv")])
    df = df[df["DISEASE/TRAIT"].isin(set(EXPOSURES) | DISEASES)
            & (pd.to_numeric(df["P-VALUE"], errors="coerce") <= 5e-8)]
    m = df["STRONGEST SNP-RISK ALLELE"].str.extract(r"^(rs\d+)-([ACGT])$")
    sign = df["95% CI (TEXT)"].str.extract(r"(increase|decrease)")[0].map({"increase": 1, "decrease": -1})
    orv = pd.to_numeric(df["OR or BETA"], errors="coerce")
    is_dz = df["DISEASE/TRAIT"].isin(DISEASES)
    # Diseases: "OR or BETA" may hold an OR or a log-odds beta. Use the increase/decrease
    # text when present; otherwise only values > 1 (unambiguous ORs) count as risk.
    dz_sign = sign.where(sign.notna(), pd.Series(np.where(orv > 1, 1.0, np.nan), index=df.index))
    sign = sign.where(~is_dz, dz_sign)
    out = pd.DataFrame({"rsid": m[0], "allele": m[1], "dir": sign, "exposure": df["DISEASE/TRAIT"]}).dropna()
    out["benefit"] = out["exposure"].map(lambda t: EXPOSURES.get(t, -1))
    # The allele that is harmful for ageing: raises BMI, or lowers education.
    harmful_is_allele = (out["dir"] * out["benefit"]) < 0
    out["harmful_allele"] = np.where(harmful_is_allele, out["allele"], "~" + out["allele"])
    # Keep rsIDs with a single consistent harmful-allele call.
    ok = out.groupby("rsid")["harmful_allele"].nunique() == 1
    return out[out["rsid"].isin(ok[ok].index)].drop_duplicates("rsid").set_index("rsid")


def exposure_orientation(study_id: str, cached_study: dict, alleles: pd.DataFrame) -> list[dict]:
    out = []
    for cs in cached_study["credible_sets"]:
        rs = [r for r in ((cs.get("variant") or {}).get("rsIds") or []) if r in alleles.index]
        if not rs:
            continue
        d = fetch_credible_set(cs["studyLocusId"])
        v, beta = d["variant"], d["beta"]
        chrom, pos = v["id"].split("_")[:2]
        if chrom == APOE_REGION[0] and APOE_REGION[1] <= int(pos) <= APOE_REGION[2]:
            continue
        a = alleles.loc[rs[0]]
        harm = a["harmful_allele"]
        # "~X" means the harmful allele is the one that is not X.
        if harm.startswith("~"):
            other = harm[1:]
            if other not in (v["referenceAllele"], v["alternateAllele"]) or beta is None:
                continue
            harm = v["alternateAllele"] if other == v["referenceAllele"] else v["referenceAllele"]
        if beta is None or harm not in (v["referenceAllele"], v["alternateAllele"]):
            continue
        beta_harmful = beta if v["alternateAllele"] == harm else -beta
        out.append({"study": study_id, "anchor": rs[0], "anchor_label": a["exposure"], "variant": v["id"],
                    "beta_harmful_allele": beta_harmful, "implied_orientation": -int(np.sign(beta_harmful))})
    return out


def locus_specificity(study_loci: list[str]) -> pd.DataFrame:
    """Other genes with strong expression/protein QTL colocalisation at each lead locus."""
    rows = []
    for sl in study_loci:
        d = fetch_credible_set(sl)
        genes = {((c["otherStudyLocus"] or {}).get("study") or {}).get("target", {}) and
                 c["otherStudyLocus"]["study"]["target"]["approvedSymbol"]
                 for c in d["colocalisation"]
                 if (((c["otherStudyLocus"] or {}).get("study") or {}).get("studyType") in DIRECTION_QTL_TYPES
                     and (c["h4"] or 0) >= H4_MIN)}
        genes.discard(None)
        rows.append({"study_locus": sl, "genes_with_strong_expr_coloc": ";".join(sorted(g for g in genes if g))})
    return pd.DataFrame(rows)


# Foote et al. 2025 frailty factors come from one genomic-SEM model with a shared orientation.
SIBLING_STUDIES = {"GCST90624046", "GCST90624047", "GCST90624048", "GCST90624049",
                   "GCST90624050", "GCST90624051"}


def orientation_table(studies: dict[str, dict], study_ids: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Expected orientation per study plus its anchor check.

    status: confirmed (>= 75% of anchors agree), contradicted (<= 25%), mixed,
    inherited from sibling factors, unverified (definition only), or no rule (e.g. telomere
    length, decline scores) - only 'contradicted' and 'no rule' studies are unusable.
    """
    alleles = exposure_alleles()
    anchors = pd.DataFrame([r for sid in study_ids for r in
                            anchor_orientation(sid, studies[sid]) + exposure_orientation(sid, studies[sid], alleles)])
    if anchors.empty:
        anchors = pd.DataFrame(columns=["study", "implied_orientation"])
    rows = []
    for sid in study_ids:
        exp = expected_orientation(studies[sid]["traitFromSource"])
        a = anchors[anchors["study"] == sid]
        n = len(a)
        agree = int((a["implied_orientation"] == exp).sum()) if exp is not None else 0
        if exp is None:
            status = "no rule"
        elif n == 0:
            sib = anchors[anchors["study"].isin(SIBLING_STUDIES)] if sid in SIBLING_STUDIES else anchors.iloc[0:0]
            status = ("inherited from sibling factors"
                      if len(sib) and (sib["implied_orientation"] == exp).mean() >= 0.8 else "unverified (definition only)")
        else:
            status = "confirmed" if agree / n >= 0.75 else "contradicted" if agree / n <= 0.25 else "mixed"
        rows.append({"study": sid, "trait": studies[sid]["traitFromSource"], "expected_orientation": exp,
                     "n_anchors": n, "n_agree": agree, "status": status})
    return pd.DataFrame(rows), anchors


def usable_orientation(tab: pd.DataFrame) -> dict[str, int]:
    ok = tab[~tab["status"].isin(["contradicted", "no rule"])]
    return dict(zip(ok["study"], ok["expected_orientation"].astype(int)))


def studies_with_genes(studies: dict[str, dict], genes: set[str], min_l2g: float = 0.2) -> list[str]:
    return sorted({sid for sid, st in studies.items() for cs in st["credible_sets"]
                   for p in cs["l2GPredictions"]["rows"]
                   if p["target"]["approvedSymbol"] in genes and p["score"] >= min_l2g})
