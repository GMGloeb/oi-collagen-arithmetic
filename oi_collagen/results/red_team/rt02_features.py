"""Red team step 2: independent Ramanujan-subspace energies, checked against site_features.tsv and p1_controls.json.

Independent implementation: Ramanujan sums from the von Sterneck closed form c_q(n) = mu(q/g) phi(q)/phi(q/g),
g = gcd(n, q) (not the cosine sum); projection by least squares on the full q-shift matrix (no SVD/rank cut-off);
and, where q | N, a second route through DFT bins k N / q with gcd(k, q) = 1.
"""
import json
import os
from math import gcd

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
TAB = os.path.join(PROJ, "results", "tables")
RAW = os.path.join(PROJ, "raw")
DER = os.path.join(PROJ, "derived")

KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8,
          P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)  # Kyte & Doolittle 1982 (standard table)
VOL = dict(A=88.6, R=173.4, N=114.1, D=111.1, C=108.5, Q=143.8, E=138.4, G=60.1, H=153.2, I=166.7, L=166.7, K=168.6,
           M=162.9, F=189.9, P=112.7, S=89.0, T=116.1, W=227.8, Y=193.6, V=140.0)  # Zamyatnin 1972


def enc(seq, name):
    if name == "pro":
        return np.array([1.0 if a == "P" else 0.0 for a in seq])
    if name == "gly":
        return np.array([1.0 if a == "G" else 0.0 for a in seq])
    if name == "charge":
        return np.array([1.0 if a in "KR" else (-1.0 if a in "DE" else 0.0) for a in seq])
    if name == "kd":
        return np.array([KD[a] for a in seq])
    if name == "vol":
        return np.array([VOL[a] for a in seq])
    raise ValueError(name)


def mobius(n):
    if n == 1:
        return 1
    res, p, m = 1, 2, n
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            res = -res
        p += 1
    if m > 1:
        res = -res
    return res


def phi(n):
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def cq(q, n):
    if q == 1:
        return 1.0
    g = gcd(int(n) % q, q)  # gcd(0, q) = q
    return mobius(q // g) * phi(q) / phi(q // g)


_cache = {}


def shift_matrix(q, N):
    key = (q, N)
    if key not in _cache:
        base = np.array([cq(q, n) for n in range(q)])
        n = np.arange(N)
        _cache[key] = np.column_stack([base[(n - l) % q] for l in range(q)])
    return _cache[key]


def proj_energy_lstsq(x, q):
    A = shift_matrix(q, len(x))
    coef, *_ = np.linalg.lstsq(A, x, rcond=None)
    px = A @ coef
    return float(px @ px)


def proj_energy_dft(x, q):
    N = len(x)
    assert N % q == 0
    X = np.fft.fft(x)
    bins = [(k * N // q) % N for k in range(1, q + 1) if gcd(k, q) == 1]
    return float(np.sum(np.abs(X[bins]) ** 2) / N)


def share(x, q, method="auto"):
    x = x - x.mean()
    tot = float(x @ x)
    if q > len(x):
        return np.nan
    if tot == 0:
        return np.nan
    if method == "dft" or (method == "auto" and len(x) % q == 0):
        return proj_energy_dft(x, q) / tot
    return proj_energy_lstsq(x, q) / tot


def helix(gene):
    acc = {"COL1A1": "P02452", "COL1A2": "P08123"}[gene]
    seq = json.load(open(os.path.join(RAW, f"uniprot_{acc}.json")))["sequence"]["value"]
    hc = json.load(open(os.path.join(DER, "collagen_I_helix_coordinates.json")))[gene]
    return seq[hc["helix_start"] - 1: hc["helix_end"]]


def window(t, W):
    a, b = max(t - W // 2, 1), min(t + W // 2 - 1, 338)
    return (a - 1) * 3, b * 3


def main():
    out = {}
    H = {g: helix(g) for g in ("COL1A1", "COL1A2")}
    # --- check the closed-form c_q against the cosine definition, and lstsq vs DFT for q | N ---
    worst_cq = max(abs(cq(q, n) - sum(np.cos(2 * np.pi * k * n / q) for k in range(1, q + 1) if gcd(k, q) == 1))
                   for q in range(1, 25) for n in range(0, 50))
    rng = np.random.default_rng(99)
    worst_route = 0.0
    for _ in range(100):
        x = rng.normal(size=36)
        for q in (2, 3, 4, 6, 9, 12, 18):
            worst_route = max(worst_route, abs(proj_energy_dft(x, q) - proj_energy_lstsq(x, q)))
    out["check_cq_closed_form_vs_cosine"] = worst_cq
    out["check_lstsq_vs_dft_qdivN"] = worst_route

    # --- random sample of F1 cells in site_features.tsv ---
    sf = pd.read_csv(os.path.join(TAB, "site_features.tsv"), sep="\t", low_memory=False)
    f1cols = [c for c in sf.columns if c.startswith("f1_")]
    out["n_f1_columns"] = len(f1cols)
    rs = np.random.default_rng(2026)
    n_samp = 600
    rows = rs.integers(0, len(sf), size=n_samp)
    cols = rs.choice(f1cols, size=n_samp)
    recs = []
    for i, c in zip(rows, cols):
        _, e, w, q = c.split("_")
        W = int(w[1:]) // 3
        q = int(q[1:])
        r = sf.iloc[i]
        lo, hi = window(int(r.triplet), W)
        x = enc(H[r.gene][lo:hi], e)
        mine = share(x, q)
        theirs = r[c]
        recs.append(dict(gene=r.gene, triplet=int(r.triplet), col=c, N=hi - lo, mine=mine, theirs=theirs,
                         absdiff=(abs(mine - theirs) if not (np.isnan(mine) and np.isnan(theirs)) else 0.0)))
    df = pd.DataFrame(recs)
    df.to_csv(os.path.join(HERE, "rt02_f1_sample.tsv"), sep="\t", index=False)
    both_nan = int((df.mine.isna() & df.theirs.isna()).sum())
    one_nan = int((df.mine.isna() ^ df.theirs.isna()).sum())
    out["f1_sample"] = {"n": n_samp, "max_abs_diff": float(df.absdiff.max()), "n_absdiff_gt_1e-9": int((df.absdiff > 1e-9).sum()),
                        "both_nan": both_nan, "one_nan_only": one_nan,
                        "n_q_divides_N": int(sum(int(c.split('_')[3][1:]) <= n and n % int(c.split('_')[3][1:]) == 0
                                                 for c, n in zip(df.col, df.N)))}
    # all primary F1 cells, every unit (full check of the 6 confirmatory features)
    prim = [f"f1_{e}_w36_q{q}" for e in ("pro", "charge") for q in (3, 6, 9)]
    worst = 0.0
    nn = 0
    for _, r in sf.iterrows():
        lo, hi = window(int(r.triplet), 12)
        for c in prim:
            e, q = c.split("_")[1], int(c.split("_")[3][1:])
            m = share(enc(H[r.gene][lo:hi], e), q, method="lstsq")
            t = r[c]
            if np.isnan(m) and np.isnan(t):
                nn += 1
                continue
            worst = max(worst, abs(m - t))
    out["f1_primary_all_units_max_abs_diff_lstsq_route"] = worst
    out["f1_primary_both_nan_cells"] = nn
    out["f1_primary_nan_count_in_table"] = {c: int(sf[c].isna().sum()) for c in prim}
    # F2 and context features
    hp = sf.helix_pos.to_numpy()
    ph = ((hp - 1) % 234) / 234
    out["f2_max_abs_diff"] = float(max(np.abs(np.sin(2 * np.pi * ph) - sf.f2_sin_234).max(),
                                       np.abs(np.cos(2 * np.pi * ph) - sf.f2_cos_234).max()))
    worst_ctx = 0
    for _, r in sf.sample(200, random_state=1).iterrows():
        s = H[r.gene]
        for k in range(-2, 3):
            tt = int(r.triplet) + k
            for j, lab in ((1, "X"), (2, "Y")):
                aa = s[3 * (tt - 1) + j] if 1 <= tt <= 338 else None
                pro = 1.0 if aa == "P" else 0.0
                chg = 0.0 if aa is None else (1.0 if aa in "KR" else (-1.0 if aa in "DE" else 0.0))
                worst_ctx = max(worst_ctx, abs(pro - r[f"ctx{k:+d}{lab}_pro"]), abs(chg - r[f"ctx{k:+d}{lab}_chg"]))
    out["b2_context_sample200_max_abs_diff"] = worst_ctx

    # --- PC1 ---
    pc1 = json.load(open(os.path.join(TAB, "p1_controls.json")))
    out["PC1"] = {}
    for g in H:
        x = enc(H[g], "gly")
        full = share(x, 3)
        mins = {}
        for W in (6, 12, 24):
            vals = []
            for t in range(1, 339):
                lo, hi = window(t, W)
                vals.append(share(x[lo:hi], 3, method="lstsq"))
            mins[f"w{3 * W}"] = float(np.min(vals))
        lat = np.zeros(1014)
        lat[::3] = 1
        out["PC1"][g] = {"full_q3_share_mine": full, "full_q3_share_analyst": pc1["PC1"][g]["full_helix_q3_share"],
                         "min_window_mine": mins, "min_window_analyst": pc1["PC1"][g]["min_window_q3_share"],
                         "lattice_full_q3_mine": share(lat, 3)}

    # --- PC2 observed statistics at p = 234 (alpha1 and alpha2, KD) ---
    out["PC2_obs_234"] = {}
    for g in H:
        x = enc(H[g], "kd")
        xc = x - x.mean()
        N = len(xc)
        var = float(xc @ xc) / (N - 1)
        r1 = proj_energy_lstsq(xc, 234) / (phi(234) * var)
        divs = [d for d in range(1, 235) if 234 % d == 0 and d not in (1, 3)]
        A = np.hstack([shift_matrix(d, N) for d in divs])
        coef, *_ = np.linalg.lstsq(A, xc, rcond=None)
        px = A @ coef
        dim = int(np.linalg.matrix_rank(A))
        r2 = float(px @ px) / (dim * var)
        n = np.arange(N)
        f2 = sum(abs(np.exp(-2j * np.pi * h * n / 234) @ xc) ** 2 for h in range(1, 13)) / N
        L = float(xc[:-234] @ xc[234:])
        a = pc1["PC2"][f"{g}_kd"]
        out["PC2_obs_234"][g] = {"R1_mine": r1, "R1_analyst": a["R1"]["obs_234"], "R2_mine": r2, "R2_dim": dim,
                                 "R2_dim_expected_sum_phi": sum(phi(d) for d in divs), "R2_analyst": a["R2"]["obs_234"],
                                 "F2_mine": f2, "F2_analyst": a["F2"]["obs_234"], "L_mine": L, "L_analyst": a["L"]["obs_234"]}
    with open(os.path.join(HERE, "rt02_features.json"), "w") as f:
        json.dump(out, f, indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
