from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"

for _d in (PROC, RESULTS, FIGURES):
    _d.mkdir(parents=True, exist_ok=True)
