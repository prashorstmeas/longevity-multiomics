"""Extract Murphy et al. 2003 (Nature 424:277, doi:10.1038/nature01789) RNAi lifespan data.

Source: Supplementary Table 2s "Lifespan data" (data/raw/screens/murphy2003/MOESM3_ESM.pdf),
13 panels (a)-(m). Each panel has a strain/condition line, a column header, one row per RNAi
clone, then a "control" (vector RNAi) row. DAF-16 classes come from the gene class list
(data/raw/screens/murphy2003/MOESM2_ESM.xls; Sheet1 = Class 1, up-regulated by DAF-16;
Sheet2 = Class 2, down-regulated).

Output: data/curation/murphy2003.csv, columns as in scripts/curation/SCHEMA.md.

Run from the repo root (throwaway dependencies, no project install needed):

    uv run --no-project --with pypdf --with xlrd python -I scripts/curation/murphy2003.py

Extraction decisions (verified against rendered PDF page images):
  * The PDF text layer runs std err and p-value together ("0.830.0088" = se 0.83, p 0.0088;
    "1.10.0025" = se 1.1, p 0.0025). The split is the unique one where the SE is "d.d+" and
    the p-value is "0.d+" or "<0.d+"; the script raises if a split is not unique.
  * Panel (f) is EXCLUDED: its three rows and control (13.1) duplicate the first three rows of
    panel (k) exactly (it is labelled "Group 2 RNAis from (j)"). The script asserts the
    duplication before dropping it.
  * Panel (h) prints the same control as panel (g) (15.0, se 0.61; same strain, 20C): a shared
    control. Both panels are kept, and their rows say so in notes.
  * Panels (d) and (e) print "0.0001" without "<". They are kept as exact (p_is_upper_bound=0)
    and flagged in notes, since they may be truncated "<0.0001" values.
  * Panels (k)-(m) have a second percentage column, "% avg. V" (percent of the vector mean
    averaged across trials). pct_of_control uses "% vector"; "% avg. V" goes in notes.
  * pct_of_control is always the printed "% vector" value. The script also computes
    100*mean/control and notes any difference over 1.5 points.
  * Grey shading in the PDF marks p > 0.05. pypdf cannot read shading, so it was checked
    outside this script on 18/10/2026, by eye on all five pages and with a one-off PyMuPDF pass
    that matched grey fill rectangles to the p-value column (205 p-values including panel f,
    0 mismatches). Every shaded row has p > 0.05 and every unshaded row has p <= 0.05, so
    significant_p05 (p < 0.05) matches the shading.
  * The printed "% vector" differs from 100*mean/control by more than 1.5 points in three rows:
    panel a T20G5.7 (79.8 printed, 73.8 computed; 79.8 is also F10D2.9's value two rows below,
    so it may be a copy error) and panel j F28D1.3 and K07E3.3 (about 2 points; both ns). The
    printed value is kept and the difference is noted.
  * Combined RNAi rows ("ctl-1+ctl-2", "K12G11.3+.4", "ctl-1 +K07C6.4") have combined_rnai=1
    and a blank murphy_class. The classes of their parts are in notes.
  * Probable source typos are kept as printed and explained in notes: C24B9.4 (panel a; C24B9.9
    in panels c and l and in the class list), ZK355.E (panel k; not a valid sequence name,
    perhaps ZK355.3, a Class 1 gene), and F56G4.3 pes-2 (panel k; pes-2 is F56G4.2 in panels h
    and i, though F56G4.3 is also a Class 2 gene).
  * Rows with no sequence name (daf-16, daf-2, combinations) have a blank sequence_name. In
    panel (j) the RNAi column prints "daf-16"/"daf-2" and the description repeats it; the
    gene name is recorded once. "Daf-16" (panel k) is kept with its capital letter, as printed.
  * Panel (h) row 1: the RNAi cell "C54G4.6 ASMTL" overflows into the description cell
    "ASMTL/MAF" (text layer "C54G4.6 ASMTLASMTL/MAF"). Recorded as C54G4.6 / ASMTL/MAF.
  * verbatim_row is the printed cells joined by single spaces. Gene/description text comes from
    the text layer, which keeps descriptions that the PDF display truncates. With spaces
    removed, it equals the text-layer line.

Self-checks (the script raises if any fails): row counts per panel; each verbatim_row with
spaces removed equals its text-layer line; rnai_mean, p_value and pct_of_control each appear as
tokens in verbatim_row; effect agrees with significant_p05 and pct_of_control; the direction
of every significant row agrees with mean vs control; the panel (f)/(k) duplication; and the
panel (g)/(h) shared control.

Author: Prashorst (Eric) Meas.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import pypdf
import xlrd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "screens" / "murphy2003"
PDF = RAW / "MOESM3_ESM.pdf"
XLS = RAW / "MOESM2_ESM.xls"
OUT = ROOT / "data" / "curation" / "murphy2003.csv"

COLUMNS = [
    "source_id", "table", "panel", "sequence_name", "gene_name_as_printed", "combined_rnai",
    "murphy_class", "strain_background", "condition", "rnai_mean", "rnai_se", "control_mean",
    "pct_of_control", "p_value", "p_is_upper_bound", "significant_p05", "effect",
    "verbatim_row", "notes",
]

# Gene rows per panel, counted by eye from the PDF images (panel f is excluded).
EXPECTED_ROWS = {"a": 14, "b": 9, "c": 37, "d": 13, "e": 5, "f": 3, "g": 8, "h": 24,
                 "i": 9, "j": 10, "k": 30, "l": 38, "m": 5}
EXCLUDED_PANELS = {"f"}
AVG_V_PANELS = {"k", "l", "m"}  # panels with the extra "% avg. V" column

SEQ_RE = re.compile(r"^[A-Z][A-Z0-9]*\d[A-Z0-9]*\.[0-9A-Za-z]+(?:\+\.\d+)?$")
MEAN_RE = re.compile(r"(\d+(?:\.\d+)?)$")
PCT_RE = re.compile(r"^\d+\.\d$")

# Combined clones -> component sequence names (ctl-1 = Y54G11A.6, ctl-2 = Y54G11A.5b, as printed
# in the same table).
COMBINED = {
    "ctl-1+ctl-2": ["Y54G11A.6", "Y54G11A.5b"],
    "K12G11.3+.4": ["K12G11.3", "K12G11.4"],
    "ctl-1+K07C6.4": ["Y54G11A.6", "K07C6.4"],
}

TYPO_NOTES = {
    "C24B9.4": "probable source typo: C24B9.9 (unknown) is printed in panels c and l and is in "
               "the Class 1 list; C24B9.4 is not in either class list; kept as printed",
    "ZK355.E": "probable source typo: 'ZK355.E' is not a valid sequence name (maybe ZK355.3, "
               "a Class 1 gene); kept as printed; murphy_class left blank (no exact match)",
    "F56G4.3": "possible source inconsistency: pes-2 is printed as F56G4.2 in panels h and i; "
               "F56G4.3 is also a Class 2 gene, so the class is unaffected; kept as printed",
}


def split_se_p(tok: str) -> tuple[str, str]:
    """Split a run-together 'se'+'p' token, e.g. '0.830.0088' -> ('0.83', '0.0088')."""
    cands = []
    for i in range(1, len(tok)):
        se, p = tok[:i], tok[i:]
        if re.fullmatch(r"\d+\.\d+", se) and re.fullmatch(r"<?0\.\d+", p):
            cands.append((se, p))
    if len(cands) != 1:
        raise ValueError(f"ambiguous or unparseable se/p token {tok!r}: {cands}")
    return cands[0]


def load_classes() -> dict[str, str]:
    book = xlrd.open_workbook(str(XLS))
    out: dict[str, str] = {}
    for sheet, cls in ((book.sheet_by_index(0), "1"), (book.sheet_by_index(1), "2")):
        for i in range(1, sheet.nrows):
            v = str(sheet.cell_value(i, 0)).strip().rstrip("*")
            if not re.fullmatch(r"[A-Z][A-Za-z0-9_]*\.[0-9A-Za-z]+", v):
                continue  # blanks and footnotes
            if out.get(v, cls) != cls:
                raise ValueError(f"{v} is in both class lists")
            out[v] = cls
    return out


def class_of(seq: str, classes: dict[str, str]) -> tuple[str, str]:
    """Return (class, note). Exact match first, then with isoform letters stripped."""
    if seq in classes:
        return classes[seq], ""
    base = re.sub(r"(?<=\d)[a-z]$", "", seq)
    hits = {k: v for k, v in classes.items() if re.sub(r"(?<=\d)[a-z]$", "", k) == base}
    if len(set(hits.values())) == 1:
        return next(iter(hits.values())), f"class matched via isoform-stripped ID ({', '.join(hits)})"
    return "", ""


def pdf_lines() -> list[str]:
    text = "\n".join(p.extract_text() for p in pypdf.PdfReader(str(PDF)).pages)
    return [ln.rstrip() for ln in text.splitlines() if ln.strip()]


def parse_panels(lines: list[str]) -> dict[str, dict]:
    panels: dict[str, dict] = {}
    cur = None
    for ln in lines:
        m = re.match(r"^\(([a-m])\)\s*(.*)$", ln)
        if m:
            head = m.group(2).strip()
            strain, cond = head.split(", ", 1)
            cur = panels[m.group(1)] = {"strain": strain.strip(), "condition": cond.strip(),
                                        "rows": [], "control": None}
            continue
        if cur is None or re.match(r"^RNAi\s+Gene/description", ln):
            continue
        if ln.startswith("control"):
            toks = ln.split()
            cur["control"] = {"mean": toks[1], "se": toks[2], "rest": toks[3:], "raw": ln}
            continue
        if cur["control"] is not None:
            raise ValueError(f"row after control in panel: {ln!r}")
        cur["rows"].append(ln)
    return panels


def parse_row(ln: str, has_avg: bool) -> dict:
    toks = ln.split()
    avg = toks.pop() if has_avg else ""
    pct = toks.pop()
    se, p = split_se_p(toks.pop())
    meantok = toks.pop()
    mm = MEAN_RE.search(meantok)
    mean = mm.group(1)
    glued = meantok[: mm.start()]
    if glued and not glued[-1].isalpha():
        raise ValueError(f"mean glued to non-letter label in {ln!r}")
    label = toks + ([glued] if glued else [])
    for v in [pct] + ([avg] if has_avg else []):
        if not PCT_RE.match(v):
            raise ValueError(f"bad percentage {v!r} in {ln!r}")
    return {"label": label, "mean": mean, "se": se, "p": p, "pct": pct, "avg": avg}


def build() -> list[dict]:
    classes = load_classes()
    panels = parse_panels(pdf_lines())
    if sorted(panels) != list("abcdefghijklm"):
        raise ValueError(f"panels found: {sorted(panels)}")

    # Panel f must duplicate the first three rows of panel k (rows and control) before we drop it.
    f_rows = [parse_row(r, False) for r in panels["f"]["rows"]]
    k_rows = [parse_row(r, True) for r in panels["k"]["rows"][:3]]
    for a, b in zip(f_rows, k_rows, strict=True):
        if (a["mean"], a["se"], a["p"], a["pct"]) != (b["mean"], b["se"], b["p"], b["pct"]):
            raise ValueError(f"panel f is not a duplicate of panel k: {a} vs {b}")
    if panels["f"]["control"]["mean"] != panels["k"]["control"]["mean"]:
        raise ValueError("panel f control differs from panel k")
    g_ctl, h_ctl = panels["g"]["control"], panels["h"]["control"]
    if (g_ctl["mean"], g_ctl["se"]) != (h_ctl["mean"], h_ctl["se"]):
        raise ValueError("panel g/h controls differ; shared-control note is wrong")

    out = []
    for pl, panel in panels.items():
        if len(panel["rows"]) != EXPECTED_ROWS[pl]:
            raise ValueError(f"panel {pl}: {len(panel['rows'])} rows, expected {EXPECTED_ROWS[pl]}")
        if pl in EXCLUDED_PANELS:
            continue
        ctl = panel["control"]
        for raw in panel["rows"]:
            r = parse_row(raw, pl in AVG_V_PANELS)
            notes = []
            label = r["label"]
            seq = label[0] if SEQ_RE.match(label[0]) else ""
            desc_toks = label[1:] if seq else label
            gene = " ".join(desc_toks)
            if pl == "h" and label == ["C54G4.6", "ASMTLASMTL/MAF"]:
                label = ["C54G4.6", "ASMTL", "ASMTL/MAF"]
                gene = "ASMTL/MAF"
                notes.append("RNAi cell 'C54G4.6 ASMTL' overflows into description 'ASMTL/MAF'")
            if not seq and len(desc_toks) == 2 and desc_toks[0] == desc_toks[1]:
                gene = desc_toks[0]
                notes.append(f"RNAi column prints '{gene}' and the description column repeats it")
            combined = "1" if "+" in "".join(label) else "0"
            verbatim = " ".join(label + [r["mean"], r["se"], r["p"], r["pct"]]
                                + ([r["avg"]] if r["avg"] else []))

            if combined == "1":
                key = "".join(label)
                parts = COMBINED[key]
                cls_txt = ", ".join(f"{s}={class_of(s, classes)[0] or 'none'}" for s in parts)
                notes.append(f"combined RNAi of {' + '.join(parts)}; component classes: {cls_txt}")
                if key == "ctl-1+K07C6.4":
                    gene = "ctl-1 +K07C6.4"
                    notes.append("printed 'ctl-1 +K07C6.4' (text layer 'ctl-1+K07C6.4')")
                if seq:
                    gene = ""
                cls = ""
            elif seq:
                cls, cnote = class_of(seq, classes)
                if cnote:
                    notes.append(cnote)
            else:
                cls = ""
                if gene.lower() in {"daf-16", "daf-2"}:
                    notes.append("reference RNAi (no sequence name printed)")
            if seq in TYPO_NOTES:
                notes.append(TYPO_NOTES[seq])
            if not gene and not seq:
                raise ValueError(f"no identifier in {raw!r}")
            if seq and not gene and combined == "0":
                notes.append("no gene/description printed")

            upper = r["p"].startswith("<")
            p_num = r["p"].lstrip("<")
            p_f = float(p_num)
            sig = p_f < 0.05
            pct_f = float(r["pct"])
            effect = ("shorten" if pct_f < 100 else "extend") if sig else "ns"
            if sig and pct_f == 100:
                raise ValueError(f"significant row at exactly 100%: {raw!r}")

            if pl in {"d", "e"} and r["p"] == "0.0001":
                notes.append("p printed '0.0001' without '<' (panels d/e); kept as exact, "
                             "may be truncated <0.0001")
            if pl == "h":
                notes.append("control (15.0, se 0.61) printed identically to panel g: shared control")
            if pl in AVG_V_PANELS:
                notes.append(f"% avg. V printed {r['avg']} (control row {ctl['rest'][-1]})")
            if pl == "a" and r["mean"] == "30":
                notes.append("mean printed '30' with no decimal")
            calc = 100 * float(r["mean"]) / float(ctl["mean"])
            if abs(calc - pct_f) > 1.5:
                notes.append(f"printed % vector {r['pct']} differs from 100*mean/control = {calc:.1f}")

            out.append({
                "source_id": "murphy2003", "table": "Table 2s", "panel": pl,
                "sequence_name": seq, "gene_name_as_printed": gene,
                "combined_rnai": combined, "murphy_class": cls,
                "strain_background": panel["strain"], "condition": panel["condition"],
                "rnai_mean": r["mean"], "rnai_se": r["se"], "control_mean": ctl["mean"],
                "pct_of_control": r["pct"], "p_value": p_num,
                "p_is_upper_bound": "1" if upper else "0",
                "significant_p05": "1" if sig else "0", "effect": effect,
                "verbatim_row": verbatim, "notes": "; ".join(notes),
                "_raw": raw,
            })
    return out


def self_check(rows: list[dict]) -> None:
    errors = []
    for r in rows:
        v = r["verbatim_row"]
        toks = v.split()
        if v.replace(" ", "") != r["_raw"].replace(" ", ""):
            errors.append(f"verbatim/text-layer mismatch: {v!r} vs {r['_raw']!r}")
        for col in ("rnai_mean", "pct_of_control", "rnai_se"):
            if r[col] not in toks:
                errors.append(f"{col} {r[col]!r} not in verbatim {v!r}")
        p_tok = ("<" if r["p_is_upper_bound"] == "1" else "") + r["p_value"]
        if p_tok not in toks:
            errors.append(f"p_value {p_tok!r} not in verbatim {v!r}")
        sig = float(r["p_value"]) < 0.05
        if r["significant_p05"] != ("1" if sig else "0"):
            errors.append(f"significant_p05 wrong: {v!r}")
        pct = float(r["pct_of_control"])
        want = ("shorten" if pct < 100 else "extend") if sig else "ns"
        if r["effect"] != want:
            errors.append(f"effect {r['effect']} != {want}: {v!r}")
        if sig and (float(r["rnai_mean"]) < float(r["control_mean"])) != (pct < 100):
            errors.append(f"direction of mean vs control disagrees with % vector: {v!r}")
    n = len(rows)
    want_n = sum(c for p, c in EXPECTED_ROWS.items() if p not in EXCLUDED_PANELS)
    if n != want_n:
        errors.append(f"{n} rows, expected {want_n}")
    if errors:
        raise AssertionError("self-check failed:\n" + "\n".join(errors))


def main() -> None:
    rows = build()
    self_check(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    by_panel: dict[str, int] = {}
    for r in rows:
        by_panel[r["panel"]] = by_panel.get(r["panel"], 0) + 1
    eff = {e: sum(r["effect"] == e for r in rows) for e in ("shorten", "extend", "ns")}
    print(f"wrote {len(rows)} rows to {OUT.relative_to(ROOT)}")
    print("rows per panel:", by_panel)
    print("effects:", eff)


if __name__ == "__main__":
    main()
