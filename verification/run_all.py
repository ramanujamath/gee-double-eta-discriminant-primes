"""Run every verification script (about one minute in total)."""

import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = ["check_forms.py", "check_catalog.py", "check_attainment.py", "check_descent.py",
           "check_orbits.py", "check_independence.py"]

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
