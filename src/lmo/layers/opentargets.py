"""Locus-to-gene (L2G) assignment for the GWAS layer via the Open Targets Platform.

The GWAS Catalog's MAPPED_GENE is positional (overlapping or flanking genes).
For every study selected by `genomics.select_associations` we fetch Open Targets
fine-mapped credible sets and their L2G predictions, which score each gene's
probability of being the causal gene at the locus (distance, QTL colocalisation,
coding consequences, chromatin interaction features).

Studies without harmonised summary statistics have no credible sets in Open
Targets; `coverage()` reports how many loci that affects. Responses are cached
as JSON under data/raw/opentargets/ so reruns are offline and reproducible.
Only public study accessions are sent to the API.
"""

import json
import time
import urllib.request

import numpy as np
import pandas as pd

from ..genes import map_ensembl, map_symbols, universe
from ..paths import RAW

API = "https://api.platform.opentargets.org/api/v4/graphql"
CACHE = RAW / "opentargets"
PAGE = 50

QUERY = """query($id: String!, $index: Int!, $size: Int!) {
  study(studyId: $id) {
    id traitFromSource
    credibleSets(page: {index: $index, size: $size}) {
      count
      rows {
        studyLocusId pValueMantissa pValueExponent
        variant { id rsIds }
        l2GPredictions(page: {index: 0, size: 20}) { rows { score target { id approvedSymbol } } }
      }
    }
  }
}"""


def _post(query: str, variables: dict) -> dict:
    body = json.dumps({"query": query, "variables": variables}).encode()
    req = urllib.request.Request(API, data=body, headers={"Content-Type": "application/json"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                out = json.load(r)
            if "errors" in out:
                raise RuntimeError(out["errors"])
            return out["data"]
        except Exception:
            if attempt == 4:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def fetch_study(study_id: str) -> dict:
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{study_id}.json"
    if f.exists():
        return json.loads(f.read_text())
    rows, index, meta = [], 0, None
    while True:
        d = _post(QUERY, {"id": study_id, "index": index, "size": PAGE})["study"]
        if d is None:
            meta = {"id": study_id, "traitFromSource": None, "in_open_targets": False}
            break
        meta = {"id": d["id"], "traitFromSource": d["traitFromSource"], "in_open_targets": True}
        cs = d["credibleSets"]
        rows += cs["rows"]
        index += 1
        if index * PAGE >= cs["count"]:
            break
        time.sleep(0.2)
    out = {**meta, "credible_sets": rows}
    f.write_text(json.dumps(out))
    return out


def l2g_table(study_ids: list[str]) -> pd.DataFrame:
    """Long table: study, locus, lead variant, p, gene, L2G score."""
    recs = []
    for sid in study_ids:
        d = fetch_study(sid)
        for cs in d["credible_sets"]:
            p = cs["pValueMantissa"] * 10.0 ** cs["pValueExponent"]
            rs = ",".join(cs["variant"]["rsIds"] or []) if cs["variant"] else ""
            for pred in cs["l2GPredictions"]["rows"]:
                recs.append({"study": sid, "locus": cs["studyLocusId"], "variant": rs, "p": p,
                             "ensembl": pred["target"]["id"], "symbol": pred["target"]["approvedSymbol"],
                             "l2g": pred["score"]})
    cols = ["study", "locus", "variant", "p", "ensembl", "symbol", "l2g"]
    t = pd.DataFrame(recs, columns=cols)
    if t.empty:
        return t.assign(gene=pd.Series(dtype=str))
    t["gene"] = map_ensembl(t["ensembl"]).fillna(map_symbols(t["symbol"]))
    return t.dropna(subset=["gene"])


def coverage(study_ids: list[str]) -> pd.DataFrame:
    rows = []
    for sid in study_ids:
        d = fetch_study(sid)
        n_sig = sum(cs["pValueMantissa"] * 10.0 ** cs["pValueExponent"] <= 5e-8 for cs in d["credible_sets"])
        rows.append({"study": sid, "trait": d["traitFromSource"], "in_open_targets": d["in_open_targets"],
                     "n_credible_sets": len(d["credible_sets"]), "n_gw_sig_credible_sets": n_sig})
    return pd.DataFrame(rows)


def gene_features(sel: pd.DataFrame, min_l2g: float = 0.05) -> pd.DataFrame:
    """Per family: max L2G and max L2G-weighted -log10 p across genome-wide significant loci.

    sel: output of genomics.select_associations (has 'family' and 'STUDY ACCESSION').
    """
    out = pd.DataFrame(index=universe())
    for fam in ("longevity", "ageing"):
        ids = sorted(sel.loc[sel["family"] == fam, "STUDY ACCESSION"].unique())
        t = l2g_table(ids)
        t = t[(t["p"] <= 5e-8) & (t["l2g"] >= min_l2g)]
        t = t.assign(w_mlogp=t["l2g"] * (-np.log10(t["p"].clip(lower=1e-300))).clip(upper=50))
        out[f"l2g_{fam}_max"] = t.groupby("gene")["l2g"].max()
        out[f"l2g_{fam}_weighted_mlogp"] = t.groupby("gene")["w_mlogp"].max()
    return out.fillna(0.0)
