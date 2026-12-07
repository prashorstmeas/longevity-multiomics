"""Extract C. elegans RNAi lifespan results from Sinha & Rae 2014 into data/curation/sinha2014.csv.

Source: Sinha A, Rae R (2014) A functional genomic screen for evolutionarily conserved genes
required for lifespan and immunity in germline-deficient C. elegans. PLoS One 9(8): e101970.
doi:10.1371/journal.pone.0101970 (PMC4122342).

Run from the repo root:

    uv run --no-project --with openpyxl python -I scripts/curation/sinha2014.py

Inputs, read-only, in data/raw/screens/PMC4122342/:
  - pone.0101970.s012.xlsx  Table S9: glp-1(e2141) lifespan on RNAi (vs empty vector)
  - pone.0101970.s013.xlsx  Table S10: wild type ("C. elegans WT") lifespan on RNAi
  - pone.0101970.s011.xlsx  Table S8: EXCLUDED. The sheet title says "Summary lifespan
    statistics", but the caption and the article's supplementary legend both say these are
    glp-1(e2141) animals "fed on X. nematophila", so this is a pathogen-survival (immunity)
    assay, not a lifespan assay. The script never opens it.

Output schema: scripts/curation/SCHEMA.md. One row per RNAi clone per table. The empty-vector
control rows are excluded and used only for control_mean. Expected output is 5 rows
(S9: par-5, T12G3.6; S10: daf-18, T12G3.6, par-5).

Extraction conventions:
  - rnai_mean / rnai_se are the printed "Restricted mean" Days and Std. error (OASIS restricted
    mean lifespan), not the arithmetic mean. Each row notes this.
  - No % column is printed, so pct_of_control = 100 * rnai_mean / control_mean, rounded to
    2 dp. Each row notes this.
  - p_value is the log-rank p as printed. Two S9 cells hold the text "0.0E+0.0". These are
    recorded as p_value 0 with a note ("printed 0.0E+0.0 (below display precision)"); they
    count as significant.
  - effect: "shorten"/"extend" only when p < 0.05 (sign of rnai_mean - control_mean), else "ns".
  - verbatim_row: the row's non-empty displayed cell values, in column order, joined by TABs.
    (SCHEMA.md allows spaces; tabs are used here because the gene-name cell itself contains
    spaces.) All the cells read are in General format, so the displayed value is the stored value.
  - strain_background: S9 "glp-1(e2141)"; S10 prints "C. elegans WT". Methods list N2 as the
    wild-type strain, so it is recorded as "N2 (printed 'WT')".
  - condition: Methods say glp-1(e2141) parents laid eggs at 15 C on RNAi plates and the plates
    were then shifted to 25 C to deplete the germline. The adult lifespan temperature is not
    restated, and the Methods describe no separate protocol, or temperature, for the WT assays.
    The Figure S2/S3 legends say "when fed E. coli OP50". This conflicts with the Methods
    (worms "continued to be reared on the respective RNAi clone bearing bacteria"). The script
    follows the Methods.

Self-checks (the script raises on failure): every recorded number (rnai_mean, rnai_se, n, p or
its printed text) appears as a cell in verbatim_row; the control mean appears in the control
row's cells; the significance call matches p < 0.05; the effect matches the sign of the
difference from control; the header labels are as expected; the row count is 5.

Author: Prashorst (Eric) Meas.
"""

from __future__ import annotations

import csv
from pathlib import Path

import openpyxl

REPO = Path(__file__).resolve().parents[2]
RAW = REPO / "data" / "raw" / "screens" / "PMC4122342"
OUT = REPO / "data" / "curation" / "sinha2014.csv"

COLUMNS = [
    "source_id", "table", "panel", "sequence_name", "gene_name_as_printed", "combined_rnai",
    "murphy_class", "strain_background", "condition", "rnai_mean", "rnai_se", "control_mean",
    "pct_of_control", "p_value", "p_is_upper_bound", "significant_p05", "effect",
    "verbatim_row", "notes",
]

ZERO_P_TEXT = "0.0E+0.0"

# Per-table layout, checked against the header labels at run time.
TABLES = [
    {
        "file": "pone.0101970.s012.xlsx",
        "table": "Table S9",
        "header_row": 3,
        "cols": {"name": "C", "n": "D", "mean": "E", "se": "F", "p": "N"},
        "labels": {"C3": "Name", "D3": "No. of subjects", "E3": "Restricted mean",
                   "E4": "Days", "F4": "Std. error"},
        "p_label_cell": "N3",
        "first_data_row": 5,
        "prefix": "glp-1(e2141); ",
        "strain": "glp-1(e2141)",
        "condition": ("glp-1(e2141) progeny shifted 15->25 C on RNAi plates to deplete germline "
                      "(Methods); adult lifespan temperature not restated; reared on RNAi bacteria"),
        "expected": ["par-5", "T12G3.6"],
    },
    {
        "file": "pone.0101970.s013.xlsx",
        "table": "Table S10",
        "header_row": 4,
        "cols": {"name": "A", "n": "B", "mean": "C", "se": "D", "p": "K"},
        "labels": {"A4": "Name", "B4": "No. of subjects", "C4": "Restricted mean lifespan",
                   "C5": "Days", "D5": "Std. error", "K4": "Log-rank P-value"},
        "p_label_cell": "K4",
        "first_data_row": 6,
        "prefix": "C. elegans WT; ",
        "strain": "N2 (printed 'WT')",
        "condition": "temperature not stated; RNAi feeding",
        "expected": ["daf-18", "T12G3.6", "par-5"],
    },
]

# Row-specific observations, keyed by (table, gene). Verified by eye against the xlsx.
EXTRA_NOTES = {
    ("Table S9", "par-5"): "90% and 100% mortality cells printed 'x'",
    ("Table S9", "T12G3.6"): "",
    ("Table S10", "daf-18"): ("restricted mean shorter than control but p = 0.08, not significant; "
                              "printed quartiles look odd (50% = 75% = 16 d, above restricted mean "
                              "10.93), possible source typo; daf-18 not in Figure S3 legend"),
    ("Table S10", "T12G3.6"): "",
    ("Table S10", "par-5"): "",
}


def display(cell) -> str:
    """Return the displayed text of a General-format cell (the only format used in the rows read)."""
    v = cell.value
    if v is None:
        return ""
    if cell.number_format != "General":
        raise ValueError(f"{cell.coordinate}: unexpected number format {cell.number_format!r}")
    if isinstance(v, float):
        return str(int(v)) if v.is_integer() else f"{v:.10g}"
    return str(v)


def row_cells(ws, r: int) -> list[str]:
    return [s for s in (display(c) for c in ws[r]) if s != ""]


def fmt(x: float) -> str:
    return f"{x:.10g}"


def extract() -> list[dict]:
    out = []
    for spec in TABLES:
        wb = openpyxl.load_workbook(RAW / spec["file"])
        ws = wb.worksheets[0]
        for coord, label in spec["labels"].items():
            got = str(ws[coord].value or "").strip()
            if got != label:
                raise AssertionError(f"{spec['table']} {coord}: header {got!r} != {label!r}")
        if "vs." not in "".join(str(ws[c].value or "") for c in (spec["p_label_cell"], "K5")):
            # Table S10 puts the "(vs. ...)" sub-label in K5; S9 puts it in N3.
            raise AssertionError(f"{spec['table']}: p-value comparison label not found")

        c = spec["cols"]
        control_mean = None
        control_cells: list[str] = []
        genes = []
        r = spec["first_data_row"]
        while ws[f"{c['name']}{r}"].value not in (None, ""):
            name = str(ws[f"{c['name']}{r}"].value)
            cells = row_cells(ws, r)
            if "empty vector" in name:
                if control_mean is not None:
                    raise AssertionError(f"{spec['table']}: more than one control row")
                control_mean = float(ws[f"{c['mean']}{r}"].value)
                control_n = int(ws[f"{c['n']}{r}"].value)
                control_cells = cells
                r += 1
                continue
            if not name.startswith(spec["prefix"]) or not name.endswith(" (RNAi)"):
                raise AssertionError(f"{spec['table']} row {r}: unexpected name {name!r}")
            gene = name[len(spec["prefix"]):-len(" (RNAi)")].strip()
            genes.append((r, name, gene, cells))
            r += 1
        if control_mean is None:
            raise AssertionError(f"{spec['table']}: no control row")
        if fmt(control_mean) not in control_cells:
            raise AssertionError(f"{spec['table']}: control mean not in control row cells")
        if [g for _, _, g, _ in genes] != spec["expected"]:
            raise AssertionError(f"{spec['table']}: genes {[g for _, _, g, _ in genes]}")

        for r, _name, gene, cells in genes:
            mean = float(ws[f"{c['mean']}{r}"].value)
            se = float(ws[f"{c['se']}{r}"].value)
            n = int(ws[f"{c['n']}{r}"].value)
            p_raw = ws[f"{c['p']}{r}"].value
            notes = [f"restricted mean lifespan (OASIS); n={n} vs control n={control_n}",
                     "pct_of_control computed as 100*rnai_mean/control_mean (no % column printed)"]
            if isinstance(p_raw, str):
                if p_raw.strip() != ZERO_P_TEXT:
                    raise AssertionError(f"{spec['table']} {gene}: unexpected p text {p_raw!r}")
                p = 0.0
                p_token = p_raw
                notes.append(f"p printed {ZERO_P_TEXT} (below display precision)")
            else:
                p = float(p_raw)
                p_token = fmt(p)
            if spec["table"] == "Table S9" and control_n == 201:
                notes.append("control n=201 in Table S9 but Figure S2 legend says vector n=100")
            extra = EXTRA_NOTES[(spec["table"], gene)]
            if extra:
                notes.append(extra)

            sig = int(p < 0.05)
            effect = ("shorten" if mean < control_mean else "extend") if sig else "ns"
            verbatim = "\t".join(cells)

            # Self-checks.
            for token in (fmt(mean), fmt(se), str(n), p_token):
                if token not in cells:
                    raise AssertionError(f"{spec['table']} {gene}: {token!r} not in verbatim {cells}")
            if sig != (p < 0.05) or (sig and mean == control_mean):
                raise AssertionError(f"{spec['table']} {gene}: inconsistent significance")
            if effect == "shorten" and not mean < control_mean:
                raise AssertionError(f"{spec['table']} {gene}: shorten but mean >= control")
            if effect == "extend" and not mean > control_mean:
                raise AssertionError(f"{spec['table']} {gene}: extend but mean <= control")

            is_seq = any(ch.isdigit() for ch in gene.split(".")[0]) and "." in gene
            out.append({
                "source_id": "sinha2014",
                "table": spec["table"],
                "panel": "",
                "sequence_name": gene if is_seq else "",
                "gene_name_as_printed": gene,
                "combined_rnai": 0,
                "murphy_class": "",
                "strain_background": spec["strain"],
                "condition": spec["condition"],
                "rnai_mean": fmt(mean),
                "rnai_se": fmt(se),
                "control_mean": fmt(control_mean),
                "pct_of_control": f"{100 * mean / control_mean:.2f}",
                "p_value": "0" if p == 0 else fmt(p),
                "p_is_upper_bound": 0,
                "significant_p05": sig,
                "effect": effect,
                "verbatim_row": verbatim,
                "notes": "; ".join(notes),
            })
    if len(out) != 5:
        raise AssertionError(f"expected 5 rows, got {len(out)}")
    return out


def main() -> None:
    rows = extract()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {len(rows)} rows to {OUT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
