"""Verification step 1: compare the outputs of a clean rebuild with those of the original working run.

Usage: python3 compare_rebuild.py <rebuild_results_dir> <working_results_dir> <rebuild_log> <out_json>
Each table is classed as byte-identical, equal in every value (JSON/TSV/NPZ compared value by value, keys present in
both), or different (with the first differences listed).
"""
from __future__ import annotations

import datetime
import filecmp
import json
import os
import re
import sys

import numpy as np
import pandas as pd

A, B, LOG, OUT = sys.argv[1:5]
TA, TBd = os.path.join(A, "tables"), os.path.join(B, "tables")
SKIP = {"p4_calibration_checkpoint.json"}


def cmp_json(x, y, path=""):
    diffs = []
    if isinstance(x, dict) and isinstance(y, dict):
        for k in sorted(set(x) & set(y)):
            if k in ("runtime_s",):  # wall-clock timing, not a result
                continue
            diffs += cmp_json(x[k], y[k], f"{path}/{k}")
    elif isinstance(x, list) and isinstance(y, list):
        if len(x) != len(y):
            return [f"{path}: length {len(x)} vs {len(y)}"]
        for i, (u, v) in enumerate(zip(x, y)):
            diffs += cmp_json(u, v, f"{path}[{i}]")
    elif isinstance(x, float) or isinstance(y, float):
        if not (x == y or (isinstance(x, float) and isinstance(y, float) and np.isnan(x) and np.isnan(y))):
            diffs.append(f"{path}: {x} vs {y}")
    elif x != y:
        diffs.append(f"{path}: {x} vs {y}")
    return diffs


rows = []
for fn in sorted(set(os.listdir(TA)) | set(os.listdir(TBd))):
    if fn in SKIP:
        continue
    pa, pb = os.path.join(TA, fn), os.path.join(TBd, fn)
    if not (os.path.exists(pa) and os.path.exists(pb)):
        rows.append({"file": fn, "status": "missing in " + ("working" if os.path.exists(pa) else "rebuild")})
        continue
    if filecmp.cmp(pa, pb, shallow=False):
        rows.append({"file": fn, "status": "identical"})
        continue
    if fn.endswith(".json"):
        ja, jb = json.load(open(pa)), json.load(open(pb))
        d = cmp_json(ja, jb)
        extra = sorted(set(ja) ^ set(jb)) if isinstance(ja, dict) else []
        rows.append({"file": fn, "status": "equal values" if not d else "different", "diffs": d[:10],
                     "keys_only_in_one": extra})
    elif fn.endswith(".tsv"):
        da, db = pd.read_csv(pa, sep="\t"), pd.read_csv(pb, sep="\t")
        try:
            pd.testing.assert_frame_equal(da, db, check_exact=True)
            rows.append({"file": fn, "status": "equal values"})
        except AssertionError as e:
            rows.append({"file": fn, "status": "different", "diffs": [str(e)[:500]]})
    elif fn.endswith(".npz"):
        na, nb = np.load(pa, allow_pickle=True), np.load(pb, allow_pickle=True)
        same = set(na.files) == set(nb.files) and all(np.array_equal(na[k], nb[k]) for k in na.files)
        rows.append({"file": fn, "status": "equal values" if same else "different"})
    else:
        rows.append({"file": fn, "status": "different (binary)"})

log = open(LOG).read()
m = re.search(r"all steps done in (\d+)s", log)
steps = dict((s, int(t)) for s, t in re.findall(r"=== (\w+) done in (\d+)s ===", log))
res = {
    "rebuild_dir": A, "working_dir": B,
    "finished_utc": datetime.datetime.fromtimestamp(os.path.getmtime(LOG), datetime.UTC).strftime("%Y-%m-%dT%H:%MZ"),
    "runtime_min": (int(m.group(1)) / 60) if m else None, "step_seconds": steps,
    "n_compared": len(rows), "n_identical": sum(r["status"] == "identical" for r in rows),
    "n_equal_values": sum(r["status"] == "equal values" for r in rows),
    "n_different": sum(r["status"].startswith("different") or r["status"].startswith("missing") for r in rows),
    "files": rows,
}
os.makedirs(os.path.dirname(OUT), exist_ok=True)
json.dump(res, open(OUT, "w"), indent=1)
print({k: v for k, v in res.items() if k != "files"})
for r in rows:
    if r["status"] not in ("identical",):
        print(" ", r["file"], r["status"], r.get("diffs", "")[:3] if r.get("diffs") else "", r.get("keys_only_in_one", ""))
