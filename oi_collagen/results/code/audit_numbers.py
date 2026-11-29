"""Verification step 3: trace every decimal number in a text file (REPORT.md, manuscript text) to the result tables.

Collects every numeric value in tables/*.json and tables/*.tsv (and simple derived forms: percentages, 1 - x, |x|),
then checks each decimal token in the text against them at the token's own precision (exact rounding, or within one
unit in the last place to allow for round-half differences). Prints the tokens it cannot trace, with context, for
manual review. Integers are not checked (counts are audited separately against p0_audit.json).

Usage: python3 audit_numbers.py <text_file> [<results_dir>]
"""
from __future__ import annotations

import glob
import json
import math
import os
import re
import sys

import pandas as pd

TXT = sys.argv[1]
R = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(R, "tables")


def walk(o, out):
    if isinstance(o, dict):
        for k, v in o.items():
            walk(v, out)
            try:
                out.append(float(k))
            except (TypeError, ValueError):
                pass
    elif isinstance(o, (list, tuple)):
        for v in o:
            walk(v, out)
    elif isinstance(o, bool):
        return
    elif isinstance(o, (int, float)) and math.isfinite(o):
        out.append(float(o))
    elif isinstance(o, str):
        for m in re.finditer(r"[-+]?\d+\.\d+", o):
            out.append(float(m.group()))


vals = []
for p in glob.glob(os.path.join(T, "*.json")):
    if "checkpoint" in p or "pc2_scan" in p:
        continue
    walk(json.load(open(p)), vals)
for p in glob.glob(os.path.join(T, "*.tsv")):
    if os.path.basename(p).startswith(("position_features", "site_features", "units")):
        continue
    df = pd.read_csv(p, sep="\t")
    for c in df.columns:
        if pd.api.types.is_numeric_dtype(df[c]):
            vals.extend(float(x) for x in df[c].dropna())
        else:
            for x in df[c].dropna().astype(str):
                vals.extend(float(m.group()) for m in re.finditer(r"[-+]?\d+\.\d+", x))
base = set()
for v in vals:
    for w in (v, abs(v), 100 * v, 100 * abs(v), 1 - v):
        base.add(w)
base = sorted(base)

text = open(TXT, encoding="utf-8").read().replace("−", "-")
tokens = [(m.group(), m.start()) for m in re.finditer(r"(?<![\w.])[-+]?\d+\.\d+(?![\w.])", text)]


def traced(tok):
    """'exact' if some table value rounds to the token; 'near' if within one unit in the last place; else None."""
    import bisect
    x = float(tok)
    nd = len(tok.split(".")[1])
    tol = 10 ** (-nd)
    i = bisect.bisect_left(base, x - 1.5 * tol)
    best = None
    while i < len(base) and base[i] <= x + 1.5 * tol:
        if f"{base[i]:.{nd}f}" == f"{x:.{nd}f}":  # same string as Python's own rounding of the stored value
            return "exact"
        if abs(base[i] - x) <= tol * 1.0001:
            best = "near"
        i += 1
    return best


res = [(t, p, traced(t)) for t, p in tokens]
near = [(t, p) for t, p, s in res if s == "near"]
miss = [(t, p) for t, p, s in res if s is None]
print(f"{TXT}: {len(tokens)} decimal tokens; exact {len(tokens) - len(near) - len(miss)}; "
      f"near (rounding) {len(near)}; not traced {len(miss)}")
for lab, lst in (("NEAR", near), ("NOT TRACED", miss)):
    for t, p in lst:
        ctx = text[max(0, p - 70):p + 30].replace("\n", " ")
        print(f"  {lab:10s} {t:>10}  …{ctx}…")
