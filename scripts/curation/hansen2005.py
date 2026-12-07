"""Extract RNAi lifespan results from Hansen et al. 2005 Supplementary Tables S1 and S2.

Source
------
Hansen M, Hsu AL, Dillin A, Kenyon C (2005) New genes tied to endocrine, metabolic, and
dietary regulation of lifespan from a Caenorhabditis elegans genomic RNAi screen.
PLoS Genet 1(1): e17. doi:10.1371/journal.pgen.0010017 (PMC1183531).

Inputs (read-only)
  data/raw/screens/PMC1183531/pgen.0010017.st001.doc  Table S1, "Complete Lifespan Analysis
      Data of RNAi Clones That Extend Lifespan"
  data/raw/screens/PMC1183531/pgen.0010017.st002.doc  Table S2, "Lifespan Analysis of Library
      Clones Encoding Known (Non-Neuronal) Longevity Genes"
Output
  data/curation/hansen2005.csv  (schema: scripts/curation/SCHEMA.md)

Run from the repo root:
  uv run --no-project --with olefile --with xlrd python -I scripts/curation/hansen2005.py

How the tables are stored
-------------------------
The numbers are not in the Word text stream. Each table is an embedded Excel 97 workbook
(OLE object, ObjectPool/<id>/Workbook) with a Mac PICT preview (ObjectPool/<id>/\\x02OlePres000)
that is what Word actually prints. Table S1 is one workbook with sheets "Page 1".."Page 6",
embedded six times; each copy has a different selected sheet, which is the page that copy
displays. For page N we read the sheet "Page N" from the copy whose selected sheet is
"Page N", and check that all copies agree on every cell (only the page-3 title differs by a
space). Table S2 is a single workbook with one sheet.

Numbers are taken at displayed precision: each numeric cell is rendered through its Excel
number format (e.g. 15.982 with format "0.0" -> "16.0", p 0.0029 with "0.000" -> "0.003").
The rendered sheet text is then checked against the text runs drawn in the PICT preview, so
every value in verbatim_row is what the printed page shows. Stored full precision goes in
notes only where it differs from the displayed value.

Legend facts used (Word text stream of st001.doc / st002.doc, and Europe PMC full text
Methods, https://www.ebi.ac.uk/europepmc/webservices/rest/PMC1183531/fullTextXML):
  * "Lifespan experiments were carried out at 20 C (that is, fer-15(b26); fem-1(hc17) and
    glp-1(e2141) eggs were incubated at 25 C until adulthood and lifespan analysis of adult
    animals was performed at 20 C) except for experiments marked '^', which were carried out
    at 25 C." The '^' appears after the Control value.
  * '#': "eat-2 animals raised on pat-4 or pat-6 RNAi appeared unhealthy."
  * 'a' (Extension): lifespan extension of RNAi vs control (no RNAi insert); "Repetitions of
    the same experiments are listed in order."
  * Strains: fer-15(b26); fem-1(hc17), daf-16(mu86), daf-2(e1370), glp-1(e2141),
    daf-12(rh41rh411), eat-2(ad1116); N2 wild type. p-values: log-rank vs control.
  * t = 0 is the pre-fertile period of adulthood (Methods).

Row rules
  * One row per RNAi clone per trial. Blank Gene/Cosmid rows are repeat trials of the gene
    above (carried down); panel = "Page N trial k" (page 5 carries two strain blocks, so
    "Page 5 glp-1 trial k" / "Page 5 daf-12 trial k").
  * pct_of_control = 100 + printed Extension %. p "<0.0001" -> 0.0001, p_is_upper_bound 1.
  * Table S2 has no means; clones never tested ("no bacteria" / "no growth") are skipped;
    "not significant" is kept as effect ns with blank p and pct_of_control.

Author: Prashorst (Eric) Meas.
"""

from __future__ import annotations

import csv
import itertools
import re
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import olefile
import xlrd

REPO = Path(__file__).resolve().parents[2]
RAW = REPO / "data" / "raw" / "screens" / "PMC1183531"
S1_DOC = RAW / "pgen.0010017.st001.doc"
S2_DOC = RAW / "pgen.0010017.st002.doc"
OUT = REPO / "data" / "curation" / "hansen2005.csv"

COLUMNS = [
    "source_id", "table", "panel", "sequence_name", "gene_name_as_printed", "combined_rnai",
    "murphy_class", "strain_background", "condition", "rnai_mean", "rnai_se", "control_mean",
    "pct_of_control", "p_value", "p_is_upper_bound", "significant_p05", "effect",
    "verbatim_row", "notes",
]

# Title text in the sheet -> genotype with alleles from the Table S1 legend / Methods.
STRAINS = {
    "fer-15; fem-1": "fer-15(b26); fem-1(hc17)",
    "N2": "N2",
    "daf-16": "daf-16(mu86)",
    "daf-2": "daf-2(e1370)",
    "glp-1": "glp-1(e2141)",
    "daf-12": "daf-12(rh41rh411)",
    "eat-2": "eat-2(ad1116)",
}
# Strains whose eggs developed at 25 C before adult lifespan at 20 C (S1 legend).
DEV25 = {"fer-15(b26); fem-1(hc17)", "glp-1(e2141)"}

S1_HEADER = ["Gene", "Cosmid", "Gene Function/Domain", "Control", "RNAi", "75%", "p", "n",
             "Extensiona"]
S2_SKIP = {"no bacteria", "no growth"}


# --------------------------------------------------------------------------------------
# Embedded-object access
# --------------------------------------------------------------------------------------
def embedded_objects(doc: Path) -> list[tuple[str, bytes, bytes]]:
    """Return (object id, Workbook bytes, OlePres000 PICT bytes) for each embedded sheet."""
    ole = olefile.OleFileIO(str(doc))
    out = []
    for entry in ole.listdir():
        if len(entry) == 3 and entry[0] == "ObjectPool" and entry[2] == "Workbook":
            pres = [e for e in ole.listdir()
                    if e[:2] == entry[:2] and e[2].endswith("OlePres000")]
            if len(pres) != 1:
                raise RuntimeError(f"{doc.name} {entry[1]}: expected one OlePres000")
            out.append((entry[1], ole.openstream(entry).read(), ole.openstream(pres[0]).read()))
    ole.close()
    if not out:
        raise RuntimeError(f"{doc.name}: no embedded workbook found")
    return out


def pict_text_runs(data: bytes) -> list[str]:
    """Text drawn by QuickDraw text opcodes (LongText/DHText/DVText/DHDVText) in a Mac PICT."""
    arg_len = {0x28: 4, 0x29: 1, 0x2A: 1, 0x2B: 2}
    runs, i = [], 0
    while i < len(data) - 3:
        if data[i] == 0 and data[i + 1] in arg_len:
            j = i + 2 + arg_len[data[i + 1]]
            if j < len(data):
                n = data[j]
                text = data[j + 1:j + 1 + n]
                if n and len(text) == n and all(b >= 32 and b != 127 for b in text):
                    runs.append(text.decode("mac_roman"))
                    i = j + 1 + n
                    continue
        i += 1
    return runs


# --------------------------------------------------------------------------------------
# Excel display formatting
# --------------------------------------------------------------------------------------
def _excel_round(value: float, places: int) -> Decimal:
    # Excel works to 15 significant digits, then rounds half away from zero.
    d = Decimal(f"{value:.15g}")
    return d.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


def display(book: xlrd.book.Book, cell: xlrd.sheet.Cell) -> str:
    """Render a cell as Excel displays it, for the number formats used in these tables."""
    if cell.ctype in (xlrd.XL_CELL_EMPTY, xlrd.XL_CELL_BLANK):
        return ""
    if cell.ctype == xlrd.XL_CELL_TEXT:
        return cell.value
    if cell.ctype != xlrd.XL_CELL_NUMBER:
        raise RuntimeError(f"unexpected cell type {cell.ctype}: {cell.value!r}")
    fmt = book.format_map[book.xf_list[cell.xf_index].format_key].format_str
    if fmt == "General":
        return format(Decimal(f"{cell.value:.15g}").normalize(), "f")
    m = re.fullmatch(r"0(?:\.(0+))?(%?)", fmt)
    if not m:
        raise RuntimeError(f"unhandled number format {fmt!r}")
    places = len(m.group(1) or "")
    value = cell.value * 100 if m.group(2) else cell.value
    return f"{_excel_round(value, places)}{m.group(2)}"


def sheet_text(book, sheet) -> list[list[str]]:
    return [[display(book, sheet.cell(r, c)) for c in range(sheet.ncols)]
            for r in range(sheet.nrows)]


def check_against_pict(rows: list[list[str]], pict: bytes, label: str) -> None:
    """The rendered sheet text must equal the text drawn in the printed preview."""
    def squash(s: str) -> str:
        return re.sub(r"\s+", "", s)
    sheet_s = "".join(squash(v) for row in rows for v in row)
    pict_s = "".join(squash(t) for t in pict_text_runs(pict))
    if sheet_s != pict_s:
        k = next(i for i, (a, b) in enumerate(zip(sheet_s + "\0", pict_s + "\0")) if a != b)
        raise AssertionError(f"{label}: sheet text differs from printed preview at char {k}: "
                             f"sheet {sheet_s[k - 30:k + 30]!r} vs print {pict_s[k - 30:k + 30]!r}")


# --------------------------------------------------------------------------------------
# Shared field helpers
# --------------------------------------------------------------------------------------
def parse_p(text: str) -> tuple[str, int]:
    text = text.strip()
    if text.startswith("<"):
        return text[1:], 1
    float(text)
    return text, 0


def classify(p: str, pct: str) -> tuple[str, str]:
    if not p:
        return "0", "ns"
    sig = float(p) < 0.05
    if not sig:
        return "0", "ns"
    if not pct:
        raise AssertionError(f"significant row without pct_of_control (p={p})")
    return "1", ("extend" if float(pct) > 100 else "shorten" if float(pct) < 100 else "ns")


def pct_from_extension(ext: str) -> str:
    m = re.fullmatch(r"(-?\d+)%", ext)
    if not m:
        raise AssertionError(f"unparsed extension {ext!r}")
    return str(100 + int(m.group(1)))


def stored_note(label: str, cell, shown: str) -> str | None:
    if cell.ctype == xlrd.XL_CELL_NUMBER and Decimal(shown) != Decimal(f"{cell.value:.15g}"):
        return f"{label} stored in workbook as {cell.value:.15g}, printed {shown}"
    return None


# --------------------------------------------------------------------------------------
# Table S1
# --------------------------------------------------------------------------------------
def load_s1():
    objs = embedded_objects(S1_DOC)
    books = [(oid, xlrd.open_workbook(file_contents=wb, formatting_info=True), pres)
             for oid, wb, pres in objs]
    names = [s.name for s in books[0][1].sheets()]
    if names != [f"Page {i}" for i in range(1, 7)]:
        raise AssertionError(f"Table S1 sheets {names}")
    # All copies must hold the same cells (only page-3 title spacing differs).
    ref = books[0][1]
    for oid, bk, _ in books[1:]:
        for sa, sb in zip(ref.sheets(), bk.sheets()):
            if (sa.nrows, sa.ncols) != (sb.nrows, sb.ncols):
                raise AssertionError(f"S1 copy {oid} {sa.name} shape differs")
            for r in range(sa.nrows):
                for c in range(sa.ncols):
                    va, vb = sa.cell_value(r, c), sb.cell_value(r, c)
                    if va != vb and not (isinstance(va, str) and va.startswith("Summary of")
                                         and va.replace(" ", "") == vb.replace(" ", "")):
                        raise AssertionError(f"S1 copy {oid} {sa.name} R{r}C{c}: {va!r} != {vb!r}")
    pages = {}
    for oid, bk, pres in books:
        selected = [s for s in bk.sheets() if s.sheet_selected]
        if len(selected) != 1:
            raise AssertionError(f"S1 object {oid}: {len(selected)} selected sheets")
        sh = selected[0]
        if sh.name in pages:
            raise AssertionError(f"S1 {sh.name} displayed twice")
        text = sheet_text(bk, sh)
        check_against_pict(text, pres, f"Table S1 {sh.name} (object {oid})")
        pages[sh.name] = (oid, bk, sh, text)
    if sorted(pages) != names:
        raise AssertionError(f"S1 displayed pages {sorted(pages)}")
    return [pages[n] for n in names]


def s1_rows() -> list[dict]:
    rows = []
    for oid, _bk, sh, text in load_s1():
        page = sh.name
        strain = None
        multi_block = sum(1 for r in text if r[1].startswith("Summary of")) > 1
        gene = cosmid = None
        trial = 0
        prev_blank = True
        header_seen = False
        for r, vals in enumerate(text):
            if not any(v.strip() for v in vals):
                prev_blank = True
                continue
            if vals[1].startswith("Summary of"):
                m = re.fullmatch(r"Summary of\s*(.+?)\s*lifespans", vals[1])
                strain = STRAINS[m.group(1)]
                strain_short = m.group(1)
                gene = None
                continue
            if vals[1] == "Gene":
                if vals[1:10] != S1_HEADER:
                    raise AssertionError(f"S1 {page} header {vals[1:10]}")
                header_seen = True
                prev_blank = False
                continue
            if strain is None or not header_seen:
                raise AssertionError(f"S1 {page} R{r}: data before title/header")
            notes = []
            if vals[1].strip():
                gene, cosmid = vals[1].strip(), vals[2].strip()
                trial = 1
            else:
                if gene is None or prev_blank:
                    raise AssertionError(f"S1 {page} R{r}: continuation row without gene above")
                trial += 1
                notes.append(f"repeat trial {trial} of {gene}; gene/cosmid blank in source, "
                             "carried down from row above")
            prev_blank = False
            ctrl_raw, rnai_raw, p_raw, ext_raw = vals[4], vals[5], vals[7], vals[9]
            phen = vals[10].strip() if len(vals) > 10 else ""
            ctrl = ctrl_raw.rstrip("^")
            caret = ctrl_raw.endswith("^")
            hash_mark = ext_raw.endswith("#")
            ext = ext_raw.rstrip("#")
            p, p_ub = parse_p(p_raw)
            pct = pct_from_extension(ext)
            sig, effect = classify(p, pct)

            if caret:
                condition = "25 C (experiment marked '^' after control value; legend: carried out at 25 C)"
            elif strain in DEV25:
                condition = "20 C adult lifespan (eggs incubated at 25 C until adulthood)"
            else:
                condition = "20 C"
            condition = "RNAi feeding from egg; " + condition
            notes.append(f"pct_of_control = 100 + printed Extension ({ext_raw})")
            if hash_mark:
                notes.append("'#' on Extension: legend says eat-2 animals raised on pat-4 or pat-6 "
                             "RNAi appeared unhealthy")
            if phen:
                notes.append(f"Phenotype column: {phen}")
            for label, c in (("Control", 4), ("RNAi", 5), ("p", 7)):
                n = stored_note(label, sh.cell(r, c), {4: ctrl, 5: rnai_raw, 7: p}[c])
                if n:
                    notes.append(n)
            if sig == "1" and float(p) >= 0.02:
                notes.append("p >= 0.02: significant at schema's 0.05 but not at the paper's "
                             "p < 0.02 threshold (main-text Tables 2-3)")
            if gene == "maoh-1":
                notes.append("gene printed 'maoh-1'; likely typo for maoc-1 (same cosmid "
                             "E04F6.3 is maoc-1 on all other pages and in the main text)")
            if strain.startswith("daf-12"):
                notes.append("allele as printed in S1 legend and Methods (AA86 daf-12(rh41rh411)); "
                             "main-text Table 2 legend prints daf-12(rh61rh411), which is the usual "
                             "AA86 genotype (not verified against WormBase here)")
            computed = 100 * float(rnai_raw) / float(ctrl)
            if abs(computed - float(pct)) > 1.5:
                notes.append(f"printed Extension disagrees with means: 100*RNAi/Control = "
                             f"{computed:.1f}")
            panel = f"{page} {strain_short} trial {trial}" if multi_block else f"{page} trial {trial}"
            verbatim = " ".join(v.strip() for v in vals if v.strip())
            rows.append({
                "source_id": "hansen2005", "table": "Table S1", "panel": panel, "sequence_name": cosmid,
                "gene_name_as_printed": gene, "combined_rnai": "0", "murphy_class": "",
                "strain_background": strain, "condition": condition, "rnai_mean": rnai_raw, "rnai_se": "",
                "control_mean": ctrl, "pct_of_control": pct, "p_value": p, "p_is_upper_bound": str(p_ub),
                "significant_p05": sig, "effect": effect, "verbatim_row": verbatim,
                "notes": "; ".join(notes), "_n": vals[8], "_key": (page, strain, gene),
                "_loc": f"{page} sheet row {r + 1} (object {oid})",
            })
    # Flag repeat trials whose n (deaths/total) is identical to the previous trial.
    for a, b in itertools.pairwise(rows):
        if a["_key"] == b["_key"] and a["_n"] == b["_n"]:
            for x, other in ((a, b), (b, a)):
                x["notes"] += (f"; UNCERTAIN: n {x['_n']} identical to the adjacent trial "
                               f"({other['panel']}) despite different means; possible "
                               "copy error or shared cohort in source")
    return rows


# --------------------------------------------------------------------------------------
# Table S2
# --------------------------------------------------------------------------------------
def s2_rows() -> list[dict]:
    objs = embedded_objects(S2_DOC)
    if len(objs) != 1:
        raise AssertionError(f"Table S2: {len(objs)} embedded objects")
    oid, wb, pres = objs[0]
    bk = xlrd.open_workbook(file_contents=wb, formatting_info=True)
    if bk.nsheets != 1:
        raise AssertionError("Table S2: expected one sheet")
    sh = bk.sheet_by_index(0)
    text = sheet_text(bk, sh)
    check_against_pict(text, pres, f"Table S2 (object {oid})")
    hdr = [" ".join(x.strip() for x in col if x.strip()) for col in zip(text[1], text[2])]
    if hdr[1:7] != ["Pathway/ Process", "RNAi Clone", "Scored positively in screen",
                    "Extension of lifespan in retesta", "p", "n"]:
        raise AssertionError(f"Table S2 header {hdr}")
    rows = []
    pathway = None
    for r, vals in enumerate(text[3:], start=3):
        if not any(v.strip() for v in vals):
            continue
        if vals[1].strip():
            pathway = vals[1].strip()
        clone = vals[2].strip()
        scored, ext_raw = vals[3].strip(), vals[4].strip()
        verbatim = " ".join(v.strip() for v in vals if v.strip())
        if re.sub(r"\s+", " ", scored) in S2_SKIP:
            continue  # clone never tested
        notes = [f"pathway/process: {pathway}", f"scored positively in screen: {scored}",
                 "no means printed in Table S2"]
        if ext_raw == "not significant":
            pct, p, p_ub = "", "", 0
            notes.append("printed 'not significant'; no extension or p printed")
        else:
            pct = pct_from_extension(ext_raw)
            p, p_ub = parse_p(vals[5])
            notes.append(f"pct_of_control = 100 + printed Extension ({ext_raw})")
            n = stored_note("p", sh.cell(r, 5), p)
            if n:
                notes.append(n)
        sig, effect = classify(p, pct)
        if clone == "pAD48/daf-2":
            notes.append("pAD48: previously described daf-2 RNAi clone (Dillin et al. 2002), "
                         "not the library clone; positive control of the screen")
        if clone == "daf-2":
            notes.append("library daf-2 clone (primer set sjj_Y55D5A_391.b); extension, p and n "
                         "identical to Table S1 Page 1 daf-2 trial 2, likely the same trial")
        rows.append({
            "source_id": "hansen2005", "table": "Table S2", "panel": "", "sequence_name": "",
            "gene_name_as_printed": clone, "combined_rnai": "0", "murphy_class": "",
            "strain_background": "fer-15(b26); fem-1(hc17)",
            "condition": "RNAi feeding from egg; 20 C adult lifespan (eggs incubated at 25 C until "
                         "adulthood)",
            "rnai_mean": "", "rnai_se": "", "control_mean": "", "pct_of_control": pct, "p_value": p,
            "p_is_upper_bound": str(p_ub), "significant_p05": sig, "effect": effect,
            "verbatim_row": verbatim, "notes": "; ".join(notes), "_loc": f"S2 sheet row {r + 1}",
        })
    return rows


# --------------------------------------------------------------------------------------
# Self-checks and output
# --------------------------------------------------------------------------------------
def self_check(rows: list[dict]) -> None:
    for row in rows:
        where = f"{row['table']} {row['panel']} {row['gene_name_as_printed']} ({row['_loc']})"
        tokens = row["verbatim_row"].split()
        stripped = {t.rstrip("^#") for t in tokens}
        for col in ("rnai_mean", "control_mean"):
            v = row[col]
            if v and v not in stripped:
                raise AssertionError(f"{where}: {col} {v} not a token of verbatim_row")
        p = row["p_value"]
        if p:
            tok = ("<" + p) if row["p_is_upper_bound"] == "1" else p
            if tok not in tokens:
                raise AssertionError(f"{where}: p {tok} not a token of verbatim_row")
        sig, eff, pct = row["significant_p05"], row["effect"], row["pct_of_control"]
        if sig != ("1" if p and float(p) < 0.05 else "0"):
            raise AssertionError(f"{where}: significant_p05 inconsistent with p")
        if sig == "0" and eff != "ns":
            raise AssertionError(f"{where}: non-significant row has effect {eff}")
        if sig == "1":
            want = "extend" if float(pct) > 100 else "shorten" if float(pct) < 100 else "ns"
            if eff != want:
                raise AssertionError(f"{where}: effect {eff} inconsistent with pct {pct}")
        if pct:
            ext = re.search(r"(-?\d+)%#?(?:\s|$)", row["verbatim_row"])
            if not ext or str(100 + int(ext.group(1))) != pct:
                raise AssertionError(f"{where}: pct_of_control {pct} not 100 + printed extension")
        if set(row) - set(COLUMNS) - {"_n", "_key", "_loc"}:
            raise AssertionError(f"{where}: unexpected columns")


def main() -> None:
    rows = s1_rows() + s2_rows()
    self_check(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    sig = [r for r in rows if r["significant_p05"] == "1"]
    print(f"wrote {OUT.relative_to(REPO)}: {len(rows)} rows, "
          f"{len({r['gene_name_as_printed'] for r in rows})} distinct clone labels, "
          f"significant extend {sum(r['effect'] == 'extend' for r in sig)}, "
          f"shorten {sum(r['effect'] == 'shorten' for r in sig)}, "
          f"ns {sum(r['effect'] == 'ns' for r in rows)}")


if __name__ == "__main__":
    main()
