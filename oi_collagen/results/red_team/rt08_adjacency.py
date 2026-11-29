"""Red team step 4d: how close are test units to training units across block boundaries?
For each CV repeat (prereg fold rule) and for the holdout, the fraction of test units whose nearest training unit
(same chain) is within 1 or 2 triplets, and the fraction of holdout units adjacent to a dev block."""
import json, os
import numpy as np, pandas as pd
import rt_common as R
HERE = os.path.dirname(os.path.abspath(__file__))
u, _ = R.build()
d = R.labelled(u[u.holdout == 0]).reset_index(drop=True)
out = {"cv": []}
for r in range(5):
    f = R.outer_folds(d.block_id.to_numpy(), r)
    near1 = near2 = 0
    for k in range(10):
        te, tr = d[f == k], d[f != k]
        for g in ("COL1A1", "COL1A2"):
            tt = tr[tr.gene == g].triplet.to_numpy()
            for t in te[te.gene == g].triplet:
                dist = np.min(np.abs(tt - t)) if len(tt) else 999
                near1 += dist <= 1; near2 += dist <= 2
    out["cv"].append({"repeat": r, "frac_test_within_1_triplet_of_train": near1 / len(d),
                      "frac_within_2": near2 / len(d)})
ho = R.labelled(u[u.holdout == 1])
n1 = 0
for g in ("COL1A1", "COL1A2"):
    tt = d[d.gene == g].triplet.to_numpy()
    for t in ho[ho.gene == g].triplet:
        n1 += np.min(np.abs(tt - t)) <= 1
out["holdout_frac_within_1_triplet_of_dev"] = n1 / len(ho)
# units per position: how many test units share a triplet (different alt) -- always same block, so same fold
out["max_units_per_triplet"] = int(d.groupby(["gene", "triplet"]).size().max())
out["frac_dev_units_sharing_triplet"] = float((d.groupby(["gene", "triplet"]).y.transform("size") > 1).mean())
print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(HERE, "rt08_adjacency.json"), "w"), indent=1)
