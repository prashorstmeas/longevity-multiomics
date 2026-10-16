"""Gene universe and identifier harmonisation against HGNC.

Every layer is keyed on the approved HGNC symbol of a protein-coding gene.
Symbols from older sources (GenAge, LongevityMap, supplementary tables) are
rescued through HGNC previous symbols and aliases, but only when the rescue is
unambiguous.
"""

from functools import lru_cache

import pandas as pd

from .paths import RAW


@lru_cache(maxsize=1)
def hgnc() -> pd.DataFrame:
    df = pd.read_csv(RAW / "ortho" / "hgnc_complete_set.txt", sep="\t", dtype=str, low_memory=False)
    df = df[(df["locus_group"] == "protein-coding gene") & (df["status"] == "Approved")]
    return df[["hgnc_id", "symbol", "entrez_id", "ensembl_gene_id", "uniprot_ids",
               "prev_symbol", "alias_symbol", "name", "gene_group"]].reset_index(drop=True)


def universe() -> pd.Index:
    return pd.Index(sorted(hgnc()["symbol"]), name="gene")


@lru_cache(maxsize=1)
def _symbol_map() -> dict[str, str]:
    h = hgnc()
    approved = {s.upper(): s for s in h["symbol"]}
    rescue: dict[str, set[str]] = {}
    for col in ("prev_symbol", "alias_symbol"):
        for sym, field in zip(h["symbol"], h[col]):
            if isinstance(field, str):
                for alt in field.split("|"):
                    rescue.setdefault(alt.strip().upper(), set()).add(sym)
    out = {k: next(iter(v)) for k, v in rescue.items() if len(v) == 1 and k not in approved}
    out.update(approved)
    return out


def map_symbols(symbols: pd.Series) -> pd.Series:
    """Map arbitrary symbols to approved HGNC symbols (NaN when unmapped or ambiguous)."""
    m = _symbol_map()
    return symbols.astype(str).str.strip().str.upper().map(m)


def map_entrez(ids: pd.Series) -> pd.Series:
    h = hgnc().dropna(subset=["entrez_id"])
    m = dict(zip(h["entrez_id"].astype(str), h["symbol"]))
    return ids.astype(str).str.replace(r"\.0$", "", regex=True).map(m)


def map_ensembl(ids: pd.Series) -> pd.Series:
    h = hgnc().dropna(subset=["ensembl_gene_id"])
    m = dict(zip(h["ensembl_gene_id"], h["symbol"]))
    return ids.astype(str).str.split(".").str[0].map(m)


def map_uniprot(ids: pd.Series) -> pd.Series:
    h = hgnc().dropna(subset=["uniprot_ids"])
    hits: dict[str, set[str]] = {}
    for sym, field in zip(h["symbol"], h["uniprot_ids"]):
        for u in field.split("|"):
            hits.setdefault(u.strip(), set()).add(sym)
    m = {u: next(iter(v)) for u, v in hits.items() if len(v) == 1}
    return ids.astype(str).str.split("[;,|]").str[0].str.strip().map(m)


def gene_groups() -> pd.DataFrame:
    """Long table gene -> HGNC gene group (families / complexes)."""
    h = hgnc()[["symbol", "gene_group"]].dropna()
    h = h.assign(group=h["gene_group"].str.split("|")).explode("group")
    return h[["symbol", "group"]].rename(columns={"symbol": "gene"})
