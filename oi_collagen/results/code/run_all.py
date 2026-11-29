"""Rebuild every table and figure from the raw data:  python3 results/code/run_all.py

Order: P0 audit -> P1 controls -> P3 confirmatory (H1, H2; writes site_features.tsv) -> P3 H3 -> P4 exploratory ->
figures -> environment.txt. All seeds are fixed in the scripts. Runtime on a 2-core laptop: about 25 minutes.
"""
from __future__ import annotations

import importlib
import os
import platform
import subprocess
import sys
import time

CODE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, CODE)
STEPS = ["p0_audit", "p1_controls", "p3_confirm", "p3_h3", "p4_explore", "p4_period_scan", "p4_calibration", "update_ledger", "figures"]


def environment():
    pk = ["numpy", "scipy", "pandas", "sklearn", "statsmodels", "matplotlib", "joblib"]
    lines = [f"python {platform.python_version()} ({platform.platform()})"]
    for p in pk:
        try:
            m = importlib.import_module(p)
            lines.append(f"{p} {m.__version__}")
        except Exception as e:  # pragma: no cover
            lines.append(f"{p} MISSING ({e})")
    lines.append("BLAS threads: default; results are deterministic given the fixed seeds (checked by re-running).")
    with open(os.path.join(os.path.dirname(CODE), "environment.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")


def main():
    t0 = time.time()
    for s in STEPS:
        t = time.time()
        print(f"=== {s} ===", flush=True)
        r = subprocess.run([sys.executable, os.path.join(CODE, f"{s}.py")], cwd=CODE)
        if r.returncode != 0:
            sys.exit(f"step {s} failed with exit code {r.returncode}")
        print(f"=== {s} done in {time.time() - t:.0f}s ===", flush=True)
    environment()
    print(f"all steps done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
