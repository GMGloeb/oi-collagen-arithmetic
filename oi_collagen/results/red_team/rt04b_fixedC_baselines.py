"""Red team step 3c: B0 / B1 / B2 at fixed penalties (no inner-CV selection), 5 repeats, to test whether
'local context hurts' (B2 < B1) is a property of the features or of log-loss-based penalty selection."""
import json, os
import numpy as np
import rt_common as R

HERE = os.path.dirname(os.path.abspath(__file__))

def main():
    u, FS = R.build()
    d = R.labelled(u[u.holdout == 0]).reset_index(drop=True)
    y = d.y.to_numpy()
    boots = R.block_boot(d, B=1000, seed=5)
    out = {"auroc": {}, "deltas": {}}
    P = {}
    for C in (0.01, 0.1, 1.0, 100.0):
        for m in ("B0", "B1", "B2"):
            P[(m, C)] = [R.cv_oof(d, FS[m], r, fixed_C=C)[0] for r in range(5)]
            out["auroc"][f"{m}@C={C:g}"] = float(np.mean([R.auc(y, p) for p in P[(m, C)]]))
        for a, b in (("B2", "B1"), ("B1", "B0"), ("B2", "B0")):
            pt, lo, hi, p = R.delta_ci(y, P[(a, C)], P[(b, C)], boots)
            out["deltas"][f"{a} vs {b} @C={C:g}"] = {"delta": pt, "ci_lo": lo, "ci_hi": hi, "p": p}
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, "rt04b_fixedC_baselines.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
