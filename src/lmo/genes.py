"""Gene universe and identifier harmonisation against HGNC.

Every layer is keyed on the approved HGNC symbol of a protein-coding gene.
Symbols from older sources (GenAge, LongevityMap, supplementary tables) are
rescued through HGNC previous symbols and aliases, but only when the rescue is
unambiguous.
"""

from functools import lru_cache

import pandas as pd

from .paths import RAW

SENTINEL_TOKENS = {"NA", "NAN", "NONE", "NULL", "-"}


@lru_cache(maxsize=1)
def _hgnc_raw() -> pd.DataFrame:
    return pd.read_csv(RAW / "ortho" / "hgnc_complete_set.txt", sep="\t", dtype=str, low_memory=False)


@lru_cache(maxsize=1)
def hgnc() -> pd.DataFrame:
    df = _hgnc_raw()
    df = df[(df["locus_group"] == "protein-coding gene") & (df["status"] == "Approved")]
    return df[["hgnc_id", "symbol", "entrez_id", "ensembl_gene_id", "uniprot_ids",
               "prev_symbol", "alias_symbol", "name", "gene_group"]].reset_index(drop=True)


def universe() -> pd.Index:
    return pd.Index(sorted(hgnc()["symbol"]), name="gene")


@lru_cache(maxsize=1)
def _symbol_map() -> dict[str, str]:
    raw = _hgnc_raw()
    # Block *any* Approved HGNC symbol (including non-coding/pseudogene/readthrough) from being
    # rescued onto a protein-coding gene via an alias collision (e.g. GCOM1 -> MYZAP, HLA-H -> HFE).
    all_approved = {s.upper() for s in raw.loc[raw["status"] == "Approved", "symbol"].dropna()}
    h = hgnc()
    approved = {s.upper(): s for s in h["symbol"]}

    def _collect(col: str) -> dict[str, str]:
        hits: dict[str, set[str]] = {}
        for sym, field in zip(h["symbol"], h[col]):
            if isinstance(field, str):
                for alt in field.split("|"):
                    tok = alt.strip().upper()
                    if tok and tok not in SENTINEL_TOKENS and tok not in all_approved:
                        hits.setdefault(tok, set()).add(sym)
        return {k: next(iter(v)) for k, v in hits.items() if len(v) == 1}

    # Prioritise formal previous symbols over informal aliases so an informal alias on another
    # gene cannot shadow an unambiguous HGNC previous symbol (e.g. MPP6 -> PALS2).
    out = _collect("alias_symbol")
    out.update(_collect("prev_symbol"))
    out.update(approved)
    return out


def map_symbols(symbols: pd.Series) -> pd.Series:
    """Map arbitrary symbols to approved HGNC symbols (NaN when unmapped or ambiguous)."""
    m = _symbol_map()
    s = symbols.where(symbols.notna()).astype("string").str.strip().str.upper()
    s = s.where(~s.isin(SENTINEL_TOKENS))
    return s.map(m)


def map_entrez(ids: pd.Series) -> pd.Series:
    h = hgnc().dropna(subset=["entrez_id"])
    m = dict(zip(h["entrez_id"].astype(str), h["symbol"]))
    s = ids.where(ids.notna()).astype("string").str.strip().str.replace(r"\.0$", "", regex=True)
    return s.map(m)


def map_ensembl(ids: pd.Series) -> pd.Series:
    h = hgnc().dropna(subset=["ensembl_gene_id"])
    m = dict(zip(h["ensembl_gene_id"], h["symbol"]))
    s = ids.where(ids.notna()).astype("string").str.strip().str.split(".").str[0]
    return s.map(m)


def map_uniprot(ids: pd.Series) -> pd.Series:
    h = hgnc().dropna(subset=["uniprot_ids"])
    hits: dict[str, set[str]] = {}
    for sym, field in zip(h["symbol"], h["uniprot_ids"]):
        for u in field.split("|"):
            hits.setdefault(u.strip(), set()).add(sym)
    m = {u: next(iter(v)) for u, v in hits.items() if len(v) == 1}

    def _first_match(val) -> str | float:
        if pd.isna(val):
            return float("nan")
        for tok in str(val).replace(";", "|").replace(",", "|").split("|"):
            u = tok.strip()
            if u in m:
                return m[u]
        return float("nan")

    return ids.map(_first_match)


def gene_groups() -> pd.DataFrame:
    """Long table gene -> HGNC gene group (families / complexes)."""
    h = hgnc()[["symbol", "gene_group"]].dropna()
    h = h.assign(group=h["gene_group"].str.split("|")).explode("group")
    h["group"] = h["group"].str.strip()
    h = h[h["group"].str.len() > 0]
    return h[["symbol", "group"]].rename(columns={"symbol": "gene"})
