"""Per-site features: baselines B0-B3, Ramanujan context profile F1, D-period phase F2.

F1 and F2 depend on the wild-type sequence and position only (never on labels).
Writes tables/position_features_<gene>.tsv (all 338 Gly sites per chain) and tables/site_features.tsv (all units).
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import ramanujan as R  # noqa: E402

WINDOWS = (6, 12, 24)  # triplets -> 18, 36, 72 residues
QS = range(1, 25)
F1_ENCODINGS = ("pro", "charge", "kd", "vol", "gly")
D_PERIODS = {"234": 234.0, "232.3": 232.3, "233": 233.0}
ALT_LEVELS = ["C", "D", "E", "R", "S", "V", "W"]  # reference level: A
MARINI_A1 = {"a1_first200": (1, 200), "a1_691_823": (691, 823), "a1_910_964": (910, 964)}


def window_bounds(t: int, W: int) -> tuple[int, int, bool]:
    """Triplets [t - W/2, t + W/2 - 1] clipped to [1, 338]; returns 0-based residue slice and truncation flag."""
    a, b = t - W // 2, t + W // 2 - 1
    trunc = a < 1 or b > C.N_TRIPLETS
    a, b = max(a, 1), min(b, C.N_TRIPLETS)
    return (a - 1) * 3, b * 3, trunc


def position_features(gene: str) -> pd.DataFrame:
    s = C.helix_seq(gene)
    enc = {e: C.encode(s, e) for e in F1_ENCODINGS}
    rows = []
    for t in range(1, C.N_TRIPLETS + 1):
        hp = 3 * (t - 1) + 1
        r = {"gene": gene, "triplet": t, "helix_pos": hp}
        for W in WINDOWS:
            lo, hi, tr = window_bounds(t, W)
            r[f"w{3 * W}_len"] = hi - lo
            r[f"w{3 * W}_trunc"] = int(tr)
            for e in F1_ENCODINGS:
                sh = R.energy_shares(enc[e][lo:hi], QS)
                for q in QS:
                    r[f"f1_{e}_w{3 * W}_q{q}"] = sh[q]
        for name, p in D_PERIODS.items():
            phi = ((hp - 1) % p) / p
            r[f"f2_sin_{name}"] = np.sin(2 * np.pi * phi)
            r[f"f2_cos_{name}"] = np.cos(2 * np.pi * phi)
            r[f"f2_phase_{name}"] = phi
        # local context for B2: X and Y of triplets t-2..t+2 (0 outside the helix)
        for k in range(-2, 3):
            tt = t + k
            for j, lab in ((1, "X"), (2, "Y")):
                if 1 <= tt <= C.N_TRIPLETS:
                    aa = s[3 * (tt - 1) + j]
                    r[f"ctx{k:+d}{lab}_pro"] = C.PRO[aa]
                    r[f"ctx{k:+d}{lab}_chg"] = C.CHARGE[aa]
                else:
                    r[f"ctx{k:+d}{lab}_pro"] = 0.0
                    r[f"ctx{k:+d}{lab}_chg"] = 0.0
        r["X"], r["Y"] = s[3 * (t - 1) + 1], s[3 * (t - 1) + 2]
        rows.append(r)
    return pd.DataFrame(rows)


def baseline_columns():
    b0 = ["chain_a2"] + [f"alt_{a}" for a in ALT_LEVELS]
    spl = [f"spl{i}_{c}" for c in ("a1", "a2") for i in range(5)]
    b1 = b0 + spl + ["dist_end"]
    ctx = [f"ctx{k:+d}{lab}_{e}" for k in range(-2, 3) for lab in ("X", "Y") for e in ("pro", "chg")]
    b2 = b1 + ctx
    b3 = b2 + list(MARINI_A1)
    return {"B0": b0, "B1": b1, "B2": b2, "B3": b3}


F1_PRIMARY = [f"f1_{e}_w36_q{q}" for e in ("pro", "charge") for q in (3, 6, 9)]
F2_PRIMARY = ["f2_sin_234", "f2_cos_234"]


def build_site_features(units: pd.DataFrame | None = None) -> pd.DataFrame:
    if units is None:
        units = C.build_units()
    pf = pd.concat([position_features(g) for g in C.GENES], ignore_index=True)
    for g in C.GENES:
        pf[pf.gene == g].to_csv(os.path.join(C.TABLES, f"position_features_{g}.tsv"), sep="\t", index=False)
    u = units.copy()
    u = u.merge(pf.drop(columns=["helix_pos"]), on=["gene", "triplet"], how="left")
    u["chain_a2"] = (u.gene == "COL1A2").astype(float)
    for a in ALT_LEVELS:
        u[f"alt_{a}"] = (u.alt_aa == a).astype(float)
    B = C.ns_basis(u.helix_pos / C.HELIX_LEN, C.SPLINE_KNOTS / C.HELIX_LEN)
    for i in range(5):
        u[f"spl{i}_a1"] = B[:, i] * (1 - u.chain_a2)
        u[f"spl{i}_a2"] = B[:, i] * u.chain_a2
    u["dist_end"] = np.minimum(u.helix_pos - 1, C.HELIX_LEN - u.helix_pos).astype(float)
    for name, (lo, hi) in MARINI_A1.items():
        u[name] = ((u.gene == "COL1A1") & u.helix_pos.between(lo, hi)).astype(float)
    return u


if __name__ == "__main__":
    sf = build_site_features()
    sf.to_csv(os.path.join(C.TABLES, "site_features.tsv"), sep="\t", index=False)
    print(sf.shape)
    print(sf[["w36_trunc"]].sum())
