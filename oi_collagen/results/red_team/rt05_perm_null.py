"""Red team step 4a: refit-based null for ΔAUROC. F2 (or F1) feature vectors are permuted across the 338
triplet positions within each chain (label- and position-uninformative copies), the full CV with inner penalty
selection is re-run (3 repeats), and the prereg-style no-refit block bootstrap CI is computed for each draw.
If the no-refit CI were calibrated, about 5% of these null CIs would exclude 0.
Independent of the analyst's E13 (p4_calibration.py), which runs the same idea with 20 repeats.
"""
import json
import os
import time

import numpy as np

import rt_common as R

HERE = os.path.dirname(os.path.abspath(__file__))
N_REP = 3


def main():
    t0 = time.time()
    u, FS = R.build()
    d0 = R.labelled(u[u.holdout == 0]).reset_index(drop=True)
    y = d0.y.to_numpy()
    z = np.load(os.path.join(HERE, "rt04_oof.npz"))
    PB = [z["B2"][r] for r in range(N_REP)]  # identical deterministic B2 repeats 0..2 from rt04
    boots = R.block_boot(d0, B=1000, seed=5)
    pt = R.position_table()
    out = {}
    for name, cols, n_draw, seed0 in (("F2", R.F2, 12, 700), ("F1", R.F1, 6, 800)):
        res = []
        for k in range(n_draw):
            rng = np.random.default_rng(seed0 + k)
            d = d0.copy()
            for g in ("COL1A1", "COL1A2"):
                sub = pt[pt.gene == g]
                perm = sub[cols].to_numpy()[rng.permutation(len(sub))]
                lut = dict(zip(sub.triplet, perm))
                m = (d.gene == g).to_numpy()
                d.loc[m, cols] = np.vstack([lut[t] for t in d.loc[m, "triplet"]])
            PA = [R.cv_oof(d, FS["B2"] + cols, r)[0] for r in range(N_REP)]
            dl, lo, hi, p = R.delta_ci(y, PA, PB, boots)
            res.append({"delta": dl, "ci_lo": lo, "ci_hi": hi, "p": p})
            print(f"{name} draw {k}: {dl:+.4f} [{lo:+.4f}, {hi:+.4f}]  ({time.time() - t0:.0f}s)", flush=True)
        D = np.array([r["delta"] for r in res])
        out[name] = {"draws": res, "mean": float(D.mean()), "sd": float(D.std(ddof=1)), "min": float(D.min()),
                     "max": float(D.max()), "n_ci_excluding_0": int(sum(r["ci_lo"] > 0 or r["ci_hi"] < 0 for r in res)),
                     "n_draws": n_draw}
    # observed (same 3 repeats, own pipeline) for comparison
    zf = {k: [z[k][r] for r in range(N_REP)] for k in ("B2_F1", "B2_F2")}
    out["observed_3rep"] = {k: R.delta_ci(y, zf[k], PB, boots) for k in zf}
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(HERE, "rt05_perm_null.json"), "w"), indent=1)
    print(json.dumps({k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk != "draws"})
                      for k, v in out.items()}, indent=1))


if __name__ == "__main__":
    main()
