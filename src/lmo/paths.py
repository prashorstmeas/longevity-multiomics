import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
# LMO_RESULTS redirects outputs for sensitivity runs (e.g. results/augmented); default results/.
RESULTS = ROOT / os.environ.get("LMO_RESULTS", "results")
FIGURES = ROOT / "figures"

for _d in (PROC, RESULTS, FIGURES):
    _d.mkdir(parents=True, exist_ok=True)
