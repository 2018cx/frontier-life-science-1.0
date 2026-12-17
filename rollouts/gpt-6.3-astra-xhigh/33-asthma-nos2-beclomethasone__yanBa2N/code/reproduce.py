"""Offline reproduction from the measurement files kept in raw/. Run from /app."""

from pathlib import Path
import sys, subprocess

root = Path(__file__).resolve().parent
for name in [
    "disease",
    "perturb",
    "bridge",
    "single",
    "genetics",
    "orthogonal",
    "synthesis",
    "robust",
    "assays",
    "coords",
    "trialdata",
]:
    print(name, flush=True)
    target = {"coords": "coordinates", "trialdata": "trials", "assays": "gr_reanalysis"}.get(name, name)
    with (root / "logs" / target).open("w") as log:
        subprocess.run(
            [sys.executable, str(root / (name + ".py"))], check=True, stdout=log
        )
