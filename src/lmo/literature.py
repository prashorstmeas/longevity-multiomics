"""Literature novelty check via NCBI E-utilities (PubMed hit counts).

For each candidate gene we count PubMed records mentioning the symbol in
title/abstract together with ageing/longevity terms. Only gene symbols are sent.
Counts are a rough novelty proxy: short or ambiguous symbols can inflate them.
"""

import json
import time
import urllib.parse
import urllib.request

import pandas as pd

from .paths import PROC

URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
TERMS = "(aging[tiab] OR ageing[tiab] OR longevity[tiab] OR lifespan[tiab] OR life-span[tiab] OR senescence[tiab])"


def _count(query: str) -> int:
    q = urllib.parse.urlencode({"db": "pubmed", "term": query, "rettype": "count", "retmode": "json"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(f"{URL}?{q}", timeout=30) as r:
                return int(json.load(r)["esearchresult"]["count"])
        except Exception:
            time.sleep(2 ** attempt)
    return -1


def pubmed_counts(genes: list[str]) -> pd.DataFrame:
    cache_f = PROC / "pubmed_counts.csv"
    cache = pd.read_csv(cache_f, index_col=0) if cache_f.exists() else pd.DataFrame(
        columns=["pubmed_gene", "pubmed_gene_ageing"])
    valid = cache[(cache["pubmed_gene"] >= 0) & (cache["pubmed_gene_ageing"] >= 0)].index
    todo = [g for g in genes if g not in valid]
    rows = {}
    for g in todo:
        total = _count(f'"{g}"[tiab]')
        time.sleep(0.4)
        ageing = _count(f'"{g}"[tiab] AND {TERMS}')
        time.sleep(0.4)
        rows[g] = {"pubmed_gene": total, "pubmed_gene_ageing": ageing}
    if rows:
        new_df = pd.DataFrame.from_dict(rows, orient="index")
        cache = pd.concat([cache.drop(index=new_df.index, errors="ignore"), new_df])
        cache[(cache["pubmed_gene"] >= 0) & (cache["pubmed_gene_ageing"] >= 0)].to_csv(cache_f)
    return cache.reindex(genes)
