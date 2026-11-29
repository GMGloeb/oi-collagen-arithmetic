"""Write values.json and tables.json for build.js from the result tables (thin wrapper around results/code/values.py).
Usage: python3 make_values.py <results_dir>"""
import json
import os
import sys

R = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(R, "code"))
import values  # noqa: E402

V, TB = values.compute(R)
here = os.path.dirname(os.path.abspath(__file__))
json.dump(V, open(os.path.join(here, "values.json"), "w"), indent=1, ensure_ascii=False)
json.dump(TB, open(os.path.join(here, "tables.json"), "w"), indent=1, ensure_ascii=False)
print(f"{len(V)} values, {len(TB)} tables")
