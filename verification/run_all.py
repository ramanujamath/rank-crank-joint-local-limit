"""Run every verification script (about two minutes)."""

import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = ["check_definitions.py", "check_formulas.py", "check_saddle.py", "check_exact_counts.py"]

if __name__ == "__main__":
    failed = []
    for name in SCRIPTS:
        print(f"== {name}", flush=True)
        start = time.time()
        res = subprocess.run([sys.executable, str(HERE / name)], cwd=HERE)
        print(f"   ({time.time() - start:.0f} s)\n", flush=True)
        if res.returncode:
            failed.append(name)
    if failed:
        print("FAILED:", ", ".join(failed))
        sys.exit(1)
    print("All checks passed.")
