"""Build data/curation/curran2007.csv from Curran SP & Ruvkun G (2007) PLoS Genet 3(4):e56.

"Lifespan regulation by evolutionarily conserved genes essential for viability",
doi:10.1371/journal.pgen.0030056, PMCID PMC1847696. Schema: scripts/curation/SCHEMA.md.

Sources
  * Table 1 (eri-1(mg366), postdevelopmental RNAi): the image in data/raw/screens/PMC1847696
    (pgen.0030056.t001.jpg, 740 px) is too small to read reliably, so the rows below were
    TRANSCRIBED BY HAND from the PLoS high-resolution image (1481 x 2351 px):
    https://journals.plos.org/plosgenetics/article/figure/image?size=large&id=10.1371/journal.pgen.0030056.t001
    The means are cross-checked against every percentage quoted in the main text (TEXT_PCT).
  * Table S2 (daf-16(mgDf47);eri-1(mg366)): parsed from pgen.0030056.st002.doc. The numbers are
    plain text in the WordDocument stream (no embedded workbook / ObjectPool).
  * Table S1 (pgen.0030056.st001.doc): sequence name -> locus, used to check Table 1 loci and
    to confirm the footnote typos.
  * Table 2 (larval arrest/survival) is qualitative and deliberately excluded.

Run (throwaway deps, nothing added to the project):
  uv run --no-project --with olefile python -I scripts/curation/curran2007.py
"""

from __future__ import annotations

import csv
import struct
from pathlib import Path

import olefile

REPO = Path(__file__).resolve().parents[2]
RAW = REPO / "data" / "raw" / "screens" / "PMC1847696"
OUT = REPO / "data" / "curation" / "curran2007.csv"

SOURCE_ID = "curran2007"
CONDITION = "20 C; RNAi fed from L4/young adult (postdevelopmental); FUdR"
BG_T1 = "eri-1(mg366)"
BG_S2 = "daf-16(mgDf47);eri-1(mg366)"
T1_CONTROL_MEAN = "16.57"  # Table 1 "Vector Control" row: 16.57 0.48 17/21 150/38 NA
T1_CONTROL_SEQ = {"Y55D5A.5": "positive control (daf-2 RNAi), not a screen hit",
                  "T07A9.5": "negative control (eri-1 RNAi), not a screen hit"}

# ---------------------------------------------------------------------------------------------
# Table 1, transcribed from the PLoS high-resolution image (see module docstring), in printed
# order. Columns: sequence name, footnote superscript, locus, chromosome, group, brief
# description, mean, SE, median/25%, total n/censored n, p-value -- all as printed.
# The "Vector Control" row (16.57 0.48 17/21 150/38 NA) is held in T1_CONTROL_MEAN, not here.
# ---------------------------------------------------------------------------------------------
TABLE1 = [
    ("Y55D5A.5", "", "daf-2", "III", "SIG", "Insulin/IGF receptor tyrosine kinase", "29.63", "0.90", "31/35", "141/11", "<0.0001"),
    ("M110.4", "", "ifg-1", "II", "TRN", "Translation-initiation factor 4G", "25.74", "1.18", "27/31", "49/4", "<0.0001"),
    ("C27D11.1", "", "egl-45", "III", "TRN", "Translation-initiation factor 3a", "25.20", "0.79", "27/31", "94/10", "<0.0001"),
    ("Y54E2A.11", "", "eif-3.B", "II", "TRN", "Translation-initiation factor 3b", "25.00", "0.87", "25/31", "86/7", "<0.0001"),
    ("B0511.6", "", "", "I", "RNA", "ATP-dependent RNA helicase", "24.78", "0.85", "27/31", "80/7", "<0.0001"),
    ("F42A6.7", "", "hrp-1", "IV", "RNA", "RRM domain", "24.67", "0.74", "25/29", "67/7", "<0.0001"),
    ("F57B9.6", "f", "inf-1", "III", "TRN", "Translation-initiation factor 4A", "24.19", "1.18", "23/31", "42/0", "<0.0001"),
    ("C34E10.6", "", "atp-2", "III", "MIT", "F0F1-type ATP synthase", "23.74", "0.78", "25/29", "82/6", "<0.0001"),
    ("C14A4.5", "", "crn-5", "II", "RNA", "Exosomal 3'-5' exoribonuclease", "23.36", "0.75", "23/27", "81/11", "<0.0001"),
    ("T28F12.2", "", "unc-62", "V", "TRX", "HOX transcription factor", "22.91", "0.74", "21/29", "104/20", "<0.0001"),
    ("C34C6.6", "", "prx-5", "II", "MET", "TPR repeat-containing", "22.88", "0.66", "23/27", "61/12", "<0.0001"),
    ("D1054.14", "", "", "V", "RNA", "Predicted PRP38-like splicing factor", "22.50", "1.00", "23/27", "48/8", "<0.0001"),
    ("F19B6.1", "", "", "IV", "SIG", "Armadillo/beta-catenin/plakoglobin", "22.30", "0.77", "23/27", "65/2", "<0.0001"),
    ("F02A9.6", "", "glp-1", "III", "SIG", "Fibrillins, Ca2+-binding EGF-like", "22.00", "0.70", "19/25", "93/15", "<0.0001"),
    ("D2013.7", "", "eif-3.F", "II", "TRN", "Translation-initiation factor 3f", "21.90", "0.94", "19/29", "70/5", "<0.0001"),
    ("Y105E8B.8", "", "ero-1", "I", "TFC", "ER oxidoreductin", "21.89", "0.94", "21/27", "58/5", "<0.0001"),
    ("VC5.3", "", "npa-1", "V", "MET", "Fatty acids and vitamin A binding", "21.84", "0.70", "23/25", "82/38", "<0.0001"),
    ("C23G10.3", "", "rps-3", "III", "TRN", "40S ribosomal subunit S3", "21.80", "0.74", "21/27", "76/15", "<0.0001"),
    ("W07E6.1", "", "", "II", "RNA", "tRNA and rRNA cytosine-C5-methylase", "21.66", "0.84", "21/27", "79/14", "<0.0001"),
    ("F35B12.5", "", "sas-5", "V", "NUC", "Chromatin-binding snw family", "21.56", "0.60", "21/27", "95/9", "<0.0001"),
    ("F35G12.3", "", "sel-5", "III", "SIG", "ARK protein kinase family", "21.44", "0.69", "21/25", "85/15", "<0.0001"),
    ("F57B9.6", "f", "inf-1", "III", "TRN", "Translation-initiation factor 4A", "21.25", "0.89", "19/27", "49/1", "<0.0001"),
    ("F40F11.1", "", "rps-11", "IV", "TRN", "40S ribosomal-protein S11", "21.22", "0.66", "21/25", "71/8", "<0.0001"),
    ("K01C8.10", "", "cct-4", "II", "CHP", "Chaperonin complex", "21.19", "0.80", "21/27", "72/10", "<0.0001"),
    ("B0545.1", "", "tpa-1", "IV", "SIG", "Serine/threonine protein kinase", "21.19", "0.87", "23/25", "55/17", "<0.0001"),
    ("F26E4.6", "", "", "I", "MIT", "Cytochrome c oxidase", "21.15", "0.66", "19/27", "94/0", "<0.0001"),
    ("ZK792.3", "g", "inx-9", "IV", "SIG", "Innexin-type channels", "21.12", "0.90", "19/27", "63/11", "<0.0001"),
    ("Y105C5B.12", "h", "", "IV", "UNK", "", "21.09", "0.81", "21/25", "54/10", "<0.0001"),
    ("H28O16.1", "", "phi-37", "I", "MIT", "F0F1-type ATP synthase", "21.04", "0.65", "21/27", "102/7", "<0.0001"),
    ("F26A3.4", "", "", "I", "SIG", "Dual-specificity phosphatase", "20.95", "0.71", "19/27", "70/10", "<0.0001"),
    ("F53F4.11", "", "", "V", "UNK", "", "20.94", "0.76", "21/25", "63/13", "<0.0001"),
    ("ZC132.3", "", "", "V", "UNK", "", "20.82", "0.79", "19/25", "61/9", "<0.0001"),
    ("T27F7.3", "", "", "II", "TRN", "Translation-initiation factor 1", "20.72", "1.00", "19/27", "66/18", "0.0002"),
    ("ZK686.2", "", "", "III", "RNA", "DEAD-box ATP-dependent RNA helicase", "20.62", "0.77", "19/25", "56/4", "<0.0001"),
    ("F25G6.2", "", "", "V", "RNA", "mRNA cleavage and polyadenylation", "20.59", "0.80", "19/27", "56/7", "<0.0001"),
    ("ZK1127.5", "", "", "II", "RNA", "RNA 3'-terminal phosphate cyclase", "20.54", "0.85", "17/27", "71/22", "<0.0001"),
    ("T07A9.8", "", "", "IV", "RNA", "RNA methylase", "20.52", "0.85", "19/25", "78/22", "<0.0001"),
    ("VW02B12L.1", "", "vha-6", "II", "TFC", "Vacuolar H+-ATPase", "20.49", "0.80", "19/27", "64/6", "0.0001"),
    ("D2030.9", "", "", "I", "UNK", "WD40 repeat-containing", "20.49", "0.78", "19/25", "43/0", "0.0002"),
    ("C14F5.5", "", "sem-5", "X", "SIG", "SH2 and SH3 domains", "20.47", "0.66", "19/25", "111/28", "0.0001"),
    ("C09H10.3", "", "nuo-1", "II", "MIT", "NADH:ubiquinone oxidoreductase", "20.37", "0.86", "21/25", "46/8", "<0.0001"),
    ("Y110A7A.12", "i", "tag-300", "I", "TFC", "Vacuolar H+-ATPase", "20.34", "0.74", "19/25", "72/8", "<0.0001"),
    ("Y57A10C.5", "", "sre-25", "II", "SIG", "Serpentine receptor", "20.31", "0.77", "19/25", "58/5", "0.0003"),
    ("Y47G6A.10", "", "spg-7", "I", "PTO", "AAA+-type ATPase peptidase", "20.28", "0.78", "21/25", "60/2", "0.0001"),
    ("F08B4.1", "", "dic-1", "IV", "RNA", "DEAD box RNA helicase", "20.16", "0.71", "19/25", "77/11", "<0.0001"),
    ("F27C1.7", "", "atp-3", "I", "MIT", "Mitochondrial F1F0-ATP synthase", "20.12", "0.76", "19/25", "74/19", "0.003"),
    ("T20F10.1", "", "tag-181", "I", "SIG", "Warts/lats-like S/T kinases", "20.09", "0.61", "21/23", "75/5", "0.0001"),
    ("Y56A3A.19", "", "", "III", "MIT", "NADH-ubiquinone oxidoreductase", "20.08", "0.71", "19/25", "76/11", "<0.0001"),
    ("F43E2.7", "", "", "II", "MIT", "Mitochondrial carrier protein", "20.07", "0.86", "19/25", "61/9", "0.0001"),
    ("F52E1.1", "", "pos-1", "V", "NUC", "CCCH-type Zn-finger", "19.90", "0.89", "19/25", "65/18", "0.002"),
    ("F01F1.8", "", "cct-6", "III", "CHP", "Chaperonin complex", "19.88", "0.72", "19/25", "85/26", "0.0008"),
    ("C56G2.1", "", "", "III", "RNA", "KH and Tudor RNA-binding", "19.88", "0.58", "21/27", "107/15", "<0.0001"),
    ("F59C6.5", "", "", "I", "MIT", "NADH-ubiquinone oxidoreductase", "19.77", "0.74", "17/25", "60/3", "0.0006"),
    ("F57C9.5", "", "htp-3", "I", "NUC", "HORMA domain", "19.71", "0.74", "19/23", "50/1", "0.0001"),
    ("C48D1.2", "", "ced-3", "IV", "SIG", "Caspase, apoptotic cysteine protease", "19.68", "0.85", "19/23", "61/10", "0.0009"),
    ("F42C5.8", "j", "rps-8", "IV", "TRN", "40S ribosomal-protein S3", "19.55", "0.64", "19/23", "78/9", "0.0001"),
    ("Y65B4BR.5", "", "", "I", "TRX", "NAC/TS-N transcription factor", "19.46", "0.70", "19/23", "68/7", "0.0001"),
    ("T21B10.1", "", "", "II", "UNK", "", "19.39", "0.61", "19/23", "82/14", "0.0001"),
    ("C34D4.7", "k", "str-49", "IV", "SIG", "Serpentine receptor", "19.10", "0.49", "19/21", "99/28", "0.0001"),
    ("Y17G7B.5", "", "mcm-2", "II", "NUC", "DNA-replication licensing factor", "19.09", "0.63", "19/23", "79/15", "0.0067"),
    ("C01G8.5", "", "erm-1", "I", "SIG", "Radixin, moesin", "19.01", "0.71", "19/21", "64/19", "0.0022"),
    ("Y54E10BR.4", "", "", "I", "PTO", "RNA-binding Nob10", "19.00", "0.70", "19/21", "92/29", "0.0021"),
    ("C29F9.7", "", "pat-4", "III", "SIG", "Integrin-linked kinase", "18.78", "0.69", "17/23", "76/15", "0.0193"),
    ("M03A8.4", "", "gei-15", "X", "UNK", "", "18.78", "0.68", "19/23", "56/10", "0.0188"),
    ("ZC101.2", "", "unc-52", "II", "SIG", "Basement-membrane (HSPG) core", "18.47", "0.62", "17/23", "70/14", "0.036"),
    ("T07A9.5", "", "eri-1", "IV", "RNA", "RNA nuclease", "16.22", "0.55", "15/21", "162/30", "*"),
]

# Table 1 footnotes as printed (transcribed from the same image).
T1_FOOTNOTES = {
    "f": "Table 1 footnote f: F57B9.6 RNAi clones may hybridize to F57B9.3",
    "g": "Table 1 footnote g: ZK792.3 RNAi clone may hybridize to ZK792.2",
    "h": ("Table 1 footnote h prints 'Y105E8B.8 RNAi clone may hybridize to F20B6.2' but the "
          "superscript h is on Y105C5B.12, and F20B6.2 duplicates footnote i (Y110A7A.12); "
          "Table S1 lists 'Y105C5B.12/C06E7.1' - footnote h is a typo (likely means Y105C5B.12, "
          "possible off-target C06E7.1)"),
    "i": "Table 1 footnote i: Y110A7A.12 RNAi clone may hybridize to F20B6.2",
    "j": ("Table 1 footnote j: F42C5.8 RNAi clone may hybridize to 'F24C5.9' as printed - typo for "
          "F42C5.9 (Table S1 lists 'F42C5.8/.9')"),
    "k": "Table 1 footnote k: C34D4.7 RNAi clone may hybridize to C34D4.6 and C34D4.16",
}

# Every lifespan percentage quoted in the Results text (Europe PMC fullTextXML), keyed by the
# Table 1 sequence name; inf-1 (F57B9.6) has two clones, quoted "46% and 28%".
TEXT_PCT = {
    "Y55D5A.5": [79], "M110.4": [55], "C27D11.1": [52], "Y54E2A.11": [51], "D2013.7": [32],
    "T27F7.3": [25], "F57B9.6": [46, 28], "C23G10.3": [32], "F42C5.8": [18], "F40F11.1": [28],
    "Y105E8B.8": [32], "C14F5.5": [24], "B0545.1": [28], "T20F10.1": [21], "F35G12.3": [29],
    "C29F9.7": [13], "C34D4.7": [15], "Y57A10C.5": [23], "F02A9.6": [33], "VW02B12L.1": [24],
    "Y110A7A.12": [23], "C48D1.2": [19], "C14A4.5": [41], "F26E4.6": [28], "F27C1.7": [21],
    "C34E10.6": [43], "H28O16.1": [27], "F59C6.5": [19], "C09H10.3": [23], "Y56A3A.19": [21],
    "F43E2.7": [21], "Y47G6A.10": [22], "F08B4.1": [22], "B0511.6": [50], "ZK686.2": [24],
    "F42A6.7": [49], "C56G2.1": [20], "D1054.14": [36], "Y54E10BR.4": [15],
    "F25G6.2": [24],  # text prints "F25C6.2" (typo)
    "ZK1127.5": [24], "T07A9.8": [24], "W07E6.1": [31], "F35B12.5": [30], "F57C9.5": [19],
    "Y17G7B.5": [15], "T28F12.2": [38], "Y65B4BR.5": [17],
}

COLUMNS = ["source_id", "table", "panel", "sequence_name", "gene_name_as_printed", "combined_rnai",
           "murphy_class", "strain_background", "condition", "rnai_mean", "rnai_se", "control_mean",
           "pct_of_control", "p_value", "p_is_upper_bound", "significant_p05", "effect",
           "verbatim_row", "notes"]


def doc_text(path: Path) -> str:
    """Return the main text of a Word 97-2003 .doc via the piece table (CLX)."""
    ole = olefile.OleFileIO(str(path))
    wd = ole.openstream("WordDocument").read()
    flags = struct.unpack_from("<H", wd, 0x0A)[0]
    tbl = ole.openstream("1Table" if flags & 0x0200 else "0Table").read()
    fc_clx, lcb_clx = struct.unpack_from("<II", wd, 0x01A2)
    clx = tbl[fc_clx:fc_clx + lcb_clx]
    i = 0
    while clx[i] == 0x01:  # Prc entries (formatting), skip
        i += 3 + struct.unpack_from("<H", clx, i + 1)[0]
    if clx[i] != 0x02:
        raise ValueError(f"{path.name}: no Pcdt in CLX")
    lcb = struct.unpack_from("<I", clx, i + 1)[0]
    plc = clx[i + 5:i + 5 + lcb]
    n = (lcb - 4) // 12
    cps = struct.unpack_from(f"<{n + 1}I", plc, 0)
    parts = []
    for k in range(n):
        fc = struct.unpack_from("<I", plc, 4 * (n + 1) + 8 * k + 2)[0]
        length = cps[k + 1] - cps[k]
        if fc & 0x40000000:
            start = (fc & ~0x40000000) // 2
            parts.append(wd[start:start + length].decode("cp1252"))
        else:
            parts.append(wd[fc:fc + 2 * length].decode("utf-16le"))
    return "".join(parts)


def table_rows(text: str) -> list[list[str]]:
    """Split Word table text into rows of cells (cell mark \\x07; row end = extra \\x07)."""
    rows = []
    for raw in text.split("\x07\x07"):
        cells = [" ".join(c.replace("\xa0", " ").split()) for c in raw.split("\x07")]
        if any(cells):
            rows.append(cells)
    return rows


def parse_p(p: str) -> tuple[str, int, int | None]:
    """Return (p_value, p_is_upper_bound, significant) from a printed p cell."""
    if p == "*":  # Table 1: "*, p-value was not significant"
        return "", 0, 0
    upper = int(p.startswith("<"))
    val = p.lstrip("<")
    if val.startswith("."):
        val = "0" + val
    num = float(val)
    return val, upper, int(num < 0.05 or (upper and num <= 0.05))


def effect_of(sig: int, mean: str, control: str) -> str:
    if not sig:
        return "ns"
    return "extend" if float(mean) > float(control) else "shorten"


def build_table1() -> list[dict]:
    out = []
    for seq, fn, locus, chrom, grp, desc, mean, se, med, ncens, p in TABLE1:
        cells = [seq + (f"^{fn}" if fn else ""), locus, chrom, grp, desc, mean, se, med, ncens, p]
        pval, upper, sig = parse_p(p)
        pct = round(100 * float(mean) / float(T1_CONTROL_MEAN), 1)
        notes = ["pct_of_control computed as 100*rnai_mean/control_mean (Table 1 prints no % column)",
                 "transcribed from PLoS high-resolution Table 1 image"]
        if seq in T1_CONTROL_SEQ:
            notes.insert(0, "control: " + T1_CONTROL_SEQ[seq])
        if p == "*":
            notes.append("p printed '*' = 'p-value was not significant' (Table 1 footnote); p_value blank")
        if fn:
            notes.append(T1_FOOTNOTES[fn])
        if seq == "F57B9.6":
            notes.append("inf-1/F57B9.6 printed twice (two distinct RNAi clones, text: 46% and 28%)")
        if not locus:
            notes.append("no locus printed")
        out.append({
            "source_id": SOURCE_ID, "table": "Table 1", "panel": "", "sequence_name": seq,
            "gene_name_as_printed": locus or desc, "combined_rnai": 0, "murphy_class": "",
            "strain_background": BG_T1, "condition": CONDITION, "rnai_mean": mean, "rnai_se": se,
            "control_mean": T1_CONTROL_MEAN, "pct_of_control": f"{pct:.1f}", "p_value": pval,
            "p_is_upper_bound": upper, "significant_p05": sig, "effect": effect_of(sig, mean, T1_CONTROL_MEAN),
            "verbatim_row": " ".join(c for c in cells if c), "notes": "; ".join(notes)})
        if not locus and desc:
            out[-1]["notes"] += "; gene_name_as_printed holds the Brief Description (no locus)"
    return out


def s1_loci() -> dict[str, str]:
    """Table S1: first-listed sequence name (before '/') -> locus as printed (blank if none)."""
    rows = table_rows(doc_text(RAW / "pgen.0030056.st001.doc"))
    loci = {}
    for cells in rows:
        if len(cells) >= 2 and "." in cells[0] and cells[0][0].isalnum() and " " not in cells[0]:
            loci[cells[0].split("/")[0]] = cells[1]
    return loci


def build_s2(t1_locus: dict[str, str]) -> list[dict]:
    text = doc_text(RAW / "pgen.0030056.st002.doc")
    rows = table_rows(text)
    title = rows[0][0].split("Sequence")[0].strip()
    if "daf-16(mgDf47);eri-1(mg366)" not in title:
        raise ValueError(f"unexpected Table S2 title: {title!r}")
    header = list(rows[0])
    if header[-6:] != ["Mean", "Std. Err", "Med/ 25%", "Total/ Cens", "p-value", "% Extension"]:
        raise ValueError(f"unexpected Table S2 header: {header!r}")
    body = list(rows[1:])
    ctrl = [r for r in body if r[0] == "L4440"]
    if len(ctrl) != 1:
        raise ValueError("Table S2 vector control row (L4440) not found exactly once")
    control_mean = ctrl[0][1]
    out = []
    for cells in body:
        if len(cells) != 7:
            raise ValueError(f"Table S2 row has {len(cells)} cells: {cells!r}")
        seq, mean, se, _med, _ncens, p, ext = cells
        if seq == "L4440":
            continue
        pval, upper, sig = parse_p(p)
        pct = 100 + float(ext)
        notes = ["pct_of_control = 100 + printed % Extension",
                 "locus not printed in Table S2; gene_name_as_printed filled from Table 1 (locus, else Brief Description; loci agree with Table S1)"]
        if seq in T1_CONTROL_SEQ:
            notes.insert(0, "control: " + T1_CONTROL_SEQ[seq])
        if p == "0.05":
            notes.append("p printed '0.05' (not < 0.05) -> significant_p05 = 0")
        if sig and float(ext) > 0 and float(ext) < 10:
            notes.append("p < 0.05 but extension < 10%: paper counts clones failing to extend "
                         ">=10% in daf-16 as DAF-16-dependent (Figure 2A)")
        if seq == "F57B9.6":
            notes.append("inf-1/F57B9.6 printed twice (two clones); which S2 row matches which "
                         "Table 1 clone is not stated")
        if seq == "Y105C5B.12":
            notes.append(T1_FOOTNOTES["h"])
        if seq == "F42C5.8":
            notes.append(T1_FOOTNOTES["j"])
        out.append({
            "source_id": SOURCE_ID, "table": "Table S2", "panel": "", "sequence_name": seq,
            "gene_name_as_printed": t1_locus[seq], "combined_rnai": 0, "murphy_class": "",
            "strain_background": BG_S2, "condition": CONDITION, "rnai_mean": mean, "rnai_se": se,
            "control_mean": control_mean, "pct_of_control": f"{pct:.1f}", "p_value": pval,
            "p_is_upper_bound": upper, "significant_p05": sig, "effect": effect_of(sig, mean, control_mean),
            "verbatim_row": " ".join(c for c in cells if c), "notes": "; ".join(notes)})
    return out


def self_check(t1: list[dict], s2: list[dict], s1: dict[str, str]) -> None:
    def fail(msg):
        raise AssertionError(msg)

    if len(t1) != 66 or len(s2) != 66:
        fail(f"row counts {len(t1)}/{len(s2)}, expected 66/66")
    if sorted(r["sequence_name"] for r in t1) != sorted(r["sequence_name"] for r in s2):
        fail("Table 1 and Table S2 clone sets differ")
    for r in t1 + s2:
        v = r["verbatim_row"].split()
        for col in ("rnai_mean", "rnai_se"):
            if r[col] not in v:
                fail(f"{r['table']} {r['sequence_name']}: {col} {r[col]} not in verbatim_row")
        if r["p_value"] and not any(t.lstrip("<").lstrip("0") == r["p_value"].lstrip("0") for t in v):
            fail(f"{r['table']} {r['sequence_name']}: p {r['p_value']} not in verbatim_row")
        # effect consistency
        up = float(r["rnai_mean"]) > float(r["control_mean"])
        if (float(r["pct_of_control"]) > 100) != up and float(r["pct_of_control"]) != 100:
            fail(f"{r['table']} {r['sequence_name']}: pct vs mean direction mismatch")
        calc = 100 * float(r["rnai_mean"]) / float(r["control_mean"])
        if abs(calc - float(r["pct_of_control"])) > 0.6:
            fail(f"{r['table']} {r['sequence_name']}: pct {r['pct_of_control']} vs computed {calc:.1f}")
        exp = "ns" if not r["significant_p05"] else ("extend" if up else "shorten")
        if r["effect"] != exp:
            fail(f"{r['table']} {r['sequence_name']}: effect {r['effect']} != {exp}")
        if r["p_value"]:
            p = float(r["p_value"])
            if r["significant_p05"] != int(p < 0.05 or (r["p_is_upper_bound"] and p <= 0.05)):
                fail(f"{r['table']} {r['sequence_name']}: significance flag wrong")
    # Table 1 screen hits must all be significant extensions (the paper's 64 positives)
    for r in t1:
        if r["sequence_name"] != "T07A9.5" and r["effect"] != "extend":
            fail(f"Table 1 {r['sequence_name']} is not a significant extension")
    # Table 1 means vs percentages quoted in the main text (rounded to whole %)
    for seq, quoted in TEXT_PCT.items():
        got = sorted(round(float(r["pct_of_control"]) - 100) for r in t1 if r["sequence_name"] == seq)
        if got != sorted(quoted):
            fail(f"Table 1 {seq}: computed % {got} != text {quoted}")
    # Table 1 loci vs Table S1
    for seq, *_rest in TABLE1:
        locus = _rest[1]
        if s1.get(seq) is None:
            fail(f"{seq} missing from Table S1")
        if s1[seq] != locus:
            fail(f"{seq}: Table 1 locus {locus!r} != Table S1 {s1[seq]!r}")


def main() -> None:
    s1 = s1_loci()
    t1 = build_table1()
    t1_locus = {seq: _r[1] or _r[4] for seq, *_r in TABLE1}  # locus, else brief description
    s2 = build_s2(t1_locus)
    self_check(t1, s2, s1)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        w.writerows(t1 + s2)
    for name, rows in (("Table 1", t1), ("Table S2", s2)):
        eff = {e: sum(r["effect"] == e for r in rows) for e in ("extend", "shorten", "ns")}
        print(f"{name}: {len(rows)} rows {eff}")
    print(f"wrote {OUT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
