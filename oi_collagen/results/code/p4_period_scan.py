"""E12 (exploratory, red team of H2): is p = 234 special, or does any positional sinusoid add the same?

Also compares B2 with a 15-df position spline (flexible position) in place of the 5-df spline.
"""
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

PERIODS = [100, 117, 150, 175, 200, 234, 260, 300, 350, 400, 507]
BASE = F.baseline_columns()


def main():
    sf = pd.read_csv(os.path.join(C.TABLES, "site_features.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    sf["holdout"] = sf.holdout.astype(str).str.lower() == "true"
    sf["pos_crit"] = sf.pos_crit.astype(str).str.lower() == "true"
    for p in PERIODS:
        ph = 2 * np.pi * (sf.helix_pos - 1) / p
        sf[f"s{p}"], sf[f"c{p}"] = np.sin(ph), np.cos(ph)
    # 15-df spline per chain (14 equally spaced interior knots)
    knots = np.linspace(1, 1014, 16)
    Bx = C.ns_basis(sf.helix_pos / 1014, knots / 1014)
    spl15 = []
    for i in range(Bx.shape[1]):
        for ch, m in (("a1", 1 - sf.chain_a2), ("a2", sf.chain_a2)):
            sf[f"spl15_{i}_{ch}"] = Bx[:, i] * m
            spl15.append(f"spl15_{i}_{ch}")
    b2_flex = [c for c in BASE["B2"] if not c.startswith("spl")] + spl15
    out = {}
    for scheme in ("primary", "S3_overlap_POP"):
        lab = scheme_labels(sf, scheme)
        d = sf[(~sf.holdout) & (lab >= 0)].reset_index(drop=True)
        y = scheme_labels(d, scheme).to_numpy()
        boot = M.bootstrap_indices(d)
        PB = M.cv_predict(d, BASE["B2"], y)
        res = {}
        for p in PERIODS:
            PA = M.cv_predict(d, BASE["B2"] + [f"s{p}", f"c{p}"], y)
            r = M.delta_auc(y, PA, PB, boot)
            res[str(p)] = {k: r[k] for k in ("delta", "ci_lo", "ci_hi", "p_boot")}
            print(f"  {scheme} p={p}: Δ {r['delta']:+.4f} [{r['ci_lo']:+.4f}, {r['ci_hi']:+.4f}]", flush=True)
        PF = M.cv_predict(d, b2_flex, y)
        rf = M.delta_auc(y, PF, PB, boot)
        res["B2_spline15_vs_B2"] = {k: rf[k] for k in ("delta", "ci_lo", "ci_hi", "p_boot")}
        PF2 = M.cv_predict(d, b2_flex + F.F2_PRIMARY, y)
        rf2 = M.delta_auc(y, PF2, PF, M.bootstrap_indices(d))
        res["B2spline15+F2_vs_B2spline15"] = {k: rf2[k] for k in ("delta", "ci_lo", "ci_hi", "p_boot")}
        deltas = np.array([res[str(p)]["delta"] for p in PERIODS])
        res["rank_of_234_desc"] = int((deltas > res["234"]["delta"]).sum() + 1)
        res["n_periods"] = len(PERIODS)
        print(f"  {scheme} spline15 vs B2: {rf['delta']:+.4f}; +F2 over spline15: {rf2['delta']:+.4f} "
              f"[{rf2['ci_lo']:+.4f}, {rf2['ci_hi']:+.4f}]; rank(234) = {res['rank_of_234_desc']}", flush=True)
        out[scheme] = res
    with open(os.path.join(C.TABLES, "p4_period_scan.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
