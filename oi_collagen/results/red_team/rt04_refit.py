"""Red team step 3b: independent refit of B0, B1, B2, B2+F1, B2+F2 (5 repeats instead of 20), plus a
same-penalty comparison (F columns added at the C chosen for B2 in the same fold) to see how much of
ΔAUROC is penalty re-selection rather than information. Development blocks only.
"""
import json
import os
import time

import numpy as np
import pandas as pd

import rt_common as R

HERE = os.path.dirname(os.path.abspath(__file__))
N_REP = 5


def main():
    t0 = time.time()
    u, FS = R.build()
    d = R.labelled(u[u.holdout == 0]).reset_index(drop=True)
    y = d.y.to_numpy()
    preds, Cs = {}, {}
    for name in ("B0", "B1", "B2", "B2+F1", "B2+F2", "B0+F2"):
        preds[name], Cs[name] = [], []
        for r in range(N_REP):
            p, c = R.cv_oof(d, FS[name], r)
            preds[name].append(p)
            Cs[name].append(c)
        print(f"{name:8s} AUROC {np.mean([R.auc(y, p) for p in preds[name]]):.4f}  ({time.time() - t0:.0f}s)", flush=True)
    # same-penalty variants: use the C chosen for B2 in each fold of each repeat
    for name in ("B2+F1", "B2+F2"):
        key = name + "@C(B2)"
        preds[key] = []
        for r in range(N_REP):
            p, _ = R.cv_oof(d, FS[name], r, fixed_C=np.array(Cs["B2"][r]))
            preds[key].append(p)
    # fixed C grid (no selection at all) for B2 vs B2+F2
    for C in (0.01, 0.1, 1.0, 100.0):
        for name in ("B2", "B2+F2", "B2+F1"):
            key = f"{name}@C={C:g}"
            preds[key] = [R.cv_oof(d, FS[name], r, fixed_C=C)[0] for r in range(N_REP)]
    boots = R.block_boot(d, B=1000, seed=5)
    out = {"n_repeats": N_REP, "n_pos": int(y.sum()), "n_pop": int((y == 0).sum()),
           "auroc": {k: float(np.mean([R.auc(y, p) for p in v])) for k, v in preds.items()},
           "C_chosen_counts": {k: dict(pd.Series(np.ravel(v)).value_counts().sort_index().rename(lambda x: f"{x:g}"))
                               for k, v in Cs.items()}}
    comps = [("B2+F1", "B2"), ("B2+F2", "B2"), ("B2", "B1"), ("B1", "B0"), ("B0+F2", "B0"),
             ("B2+F1@C(B2)", "B2"), ("B2+F2@C(B2)", "B2")] + \
            [(f"B2+F2@C={C:g}", f"B2@C={C:g}") for C in (0.01, 0.1, 1.0, 100.0)] + \
            [(f"B2+F1@C={C:g}", f"B2@C={C:g}") for C in (0.01, 0.1, 1.0, 100.0)]
    out["deltas"] = {}
    for a, b in comps:
        pt, lo, hi, p = R.delta_ci(y, preds[a], preds[b], boots)
        out["deltas"][f"{a} vs {b}"] = {"delta": pt, "ci_lo": lo, "ci_hi": hi, "p": p}
        print(f"{a:16s} vs {b:10s}: {pt:+.4f} [{lo:+.4f}, {hi:+.4f}] p={p:.3f}", flush=True)
    # fraction of folds in which adding F changed the chosen C
    for name in ("B2+F1", "B2+F2"):
        a, b = np.ravel(Cs[name]), np.ravel(Cs["B2"])
        out[f"frac_folds_C_changed_{name}"] = float(np.mean(a != b))
    out["runtime_s"] = time.time() - t0
    np.savez_compressed(os.path.join(HERE, "rt04_oof.npz"), y=y, **{k.replace("+", "_").replace("@", "_at_").replace("=", ""):
                                                                     np.vstack(v) for k, v in preds.items()})
    with open(os.path.join(HERE, "rt04_refit.json"), "w") as f:
        json.dump(out, f, indent=1, default=float)
    print(json.dumps({k: out[k] for k in ("auroc", "C_chosen_counts")}, indent=1, default=float))
    print({k: v for k, v in out.items() if k.startswith("frac")}, f"{out['runtime_s']:.0f}s")


if __name__ == "__main__":
    main()
