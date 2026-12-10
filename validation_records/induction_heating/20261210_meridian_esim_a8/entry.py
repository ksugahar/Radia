"""Recheck the stored numerical comparison with the adopted limits."""

from pathlib import Path
import subprocess
import sys


folder = Path(__file__).resolve().parent
case = folder.parents[2] / "validation_test/induction_heating/meridian_esim_acceptance.py"
if __name__ == "__main__":
    raise SystemExit(subprocess.run(
        [sys.executable, str(case), str(folder / "comparison.json")],
        check=False,
    ).returncode)
