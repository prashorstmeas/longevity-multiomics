"""Literature novelty check via NCBI E-utilities (PubMed hit counts).

For each candidate gene we count PubMed records mentioning the symbol in
title/abstract together with ageing/longevity terms. Only gene symbols are sent.
Counts are a rough novelty proxy: short or ambiguous symbols can inflate them.
"""

import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

from .paths import PROC

URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
TERMS = "(aging[tiab] OR ageing[tiab] OR longevity[tiab] OR lifespan[tiab] OR life-span[tiab] OR senescence[tiab])"
# Requiring gene-context words separates gene symbols from look-alike abbreviations
# (e.g. ASL = arterial spin labelling, CAD = coronary artery disease).
GENE_CONTEXT = ("(gene[tiab] OR genes[tiab] OR protein[tiab] OR expression[tiab] OR mutation[tiab] "
                "OR variant[tiab] OR knockout[tiab] OR knockdown[tiab])")
COLS = ["pubmed_gene", "pubmed_gene_ageing", "pubmed_gene_context", "pubmed_gene_context_ageing"]


def _count(query: str) -> int:
    params = {"db": "pubmed", "term": query, "rettype": "count", "retmode": "json",
              "tool": "longevity-multiomics"}
    api_key = os.environ.get("NCBI_API_KEY")
    if api_key:
        params["api_key"] = api_key
    q = urllib.parse.urlencode(params)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(f"{URL}?{q}", timeout=30) as r:
                return int(json.load(r)["esearchresult"]["count"])
        except (urllib.error.URLError, TimeoutError, ValueError, KeyError, json.JSONDecodeError):
            time.sleep(2 ** attempt)
    return -1


def pubmed_counts(genes: list[str]) -> pd.DataFrame:
    cache_f = PROC / "pubmed_counts.csv"
    cache = pd.read_csv(cache_f, index_col=0) if cache_f.exists() else pd.DataFrame(columns=COLS)
    cache = cache.reindex(columns=COLS)
    valid = cache[(cache[COLS] >= 0).all(axis=1)].index
    todo = [g for g in genes if g not in valid]
    rows = {}
    for g in todo:
        total = _count(f'"{g}"[tiab]')
        time.sleep(0.4)
        ageing = _count(f'"{g}"[tiab] AND {TERMS}')
        time.sleep(0.4)
        ctx = _count(f'"{g}"[tiab] AND {GENE_CONTEXT}')
        time.sleep(0.4)
        ctx_ageing = _count(f'"{g}"[tiab] AND {GENE_CONTEXT} AND {TERMS}')
        time.sleep(0.4)
        rows[g] = dict(zip(COLS, (total, ageing, ctx, ctx_ageing)))
    if rows:
        new_df = pd.DataFrame.from_dict(rows, orient="index")
        cache = pd.concat([cache.drop(index=new_df.index, errors="ignore"), new_df])
        cache = cache[(cache[COLS] >= 0).all(axis=1)]
        cache.to_csv(cache_f)
    out = cache.reindex(genes)
    # Never leak -1 error sentinels into downstream tables; failed lookups return NaN.
    return out.where(out >= 0, np.nan)
