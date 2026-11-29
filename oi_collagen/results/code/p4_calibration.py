"""E13 (exploratory, red team): null calibration of ΔAUROC by adding permuted (label-uninformative) F1 / F2 copies."""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import features as F  # noqa: E402
import modeling as M  # noqa: E402
from p3_confirm import scheme_labels  # noqa: E402

N_DRAWS = 10


def main():
    sf = pd.read_csv(os.path.join(C.TABLES, "site_features.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    sf["holdout"] = sf.holdout.astype(str).str.lower() == "true"
    lab = scheme_labels(sf, "primary")
    d = sf[(~sf.holdout) & (lab >= 0)].reset_index(drop=True)
    y = scheme_labels(d, "primary").to_numpy()
    boot = M.bootstrap_indices(d)
    B2 = F.baseline_columns()["B2"]
    PB = M.cv_predict(d, B2, y)
    out = {}
    ck_path = os.path.join(C.TABLES, "p4_calibration_checkpoint.json")
    ck = json.load(open(ck_path)) if os.path.exists(ck_path) else {}
    for name, cols, seed0 in (("F1", F.F1_PRIMARY, 500), ("F2", F.F2_PRIMARY, 600)):
        res = []
        for k in range(N_DRAWS):
            key = f"{name}_{k}"
            if key in ck:  # resume: identical seeds and code, so a saved draw is reused
                res.append(ck[key])
                continue
            rng = np.random.default_rng(seed0 + k)
            dd = d.copy()
            # permute whole feature vectors across triplet positions within chain (position-level shuffle)
            for g in C.GENES:
                pos = pd.read_csv(os.path.join(C.TABLES, f"position_features_{g}.tsv"), sep="\t")[["triplet"] + cols]
                perm = pos.copy()
                perm[cols] = pos[cols].to_numpy()[rng.permutation(len(pos))]
                m = dd.gene == g
                dd.loc[m, cols] = dd.loc[m, ["triplet"]].merge(perm, on="triplet", how="left")[cols].to_numpy()
            PA = M.cv_predict(dd, B2 + cols, y)
            r = M.delta_auc(y, PA, PB, boot)
            res.append({k2: r[k2] for k2 in ("delta", "ci_lo", "ci_hi", "p_boot")})
            ck[key] = res[-1]
            with open(ck_path, "w") as f:
                json.dump(ck, f)
            print(f"  {name} draw {k}: Δ {r['delta']:+.4f} [{r['ci_lo']:+.4f}, {r['ci_hi']:+.4f}]", flush=True)
        deltas = np.array([x["delta"] for x in res])
        out[name] = {"draws": res, "mean": float(deltas.mean()), "sd": float(deltas.std(ddof=1)),
                     "min": float(deltas.min()), "max": float(deltas.max()),
                     "n_ci_excluding_0": int(sum((x["ci_lo"] > 0) or (x["ci_hi"] < 0) for x in res))}
    with open(os.path.join(C.TABLES, "p4_calibration.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: {kk: v[kk] for kk in ("mean", "sd", "min", "max", "n_ci_excluding_0")} for k, v in out.items()}))


if __name__ == "__main__":
    main()
