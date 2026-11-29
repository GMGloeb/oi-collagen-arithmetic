"""Red team step 4c: independent H3 recomputation.

alpha2 lethal-specific (P/LP rows) marks from the independent unit table (rt01), normalised Ramanujan energy
E_q = ||P_q (x - mean)||^2 / (phi(q) var), q = 20..120, N = 338. Bases from the closed-form Ramanujan sums
(rt02_features.cq) orthonormalised by pivoted QR (not SVD). Nulls: 2,000 relabellings among alpha2 POS triplets
and 2,000 circular block shuffles (fewer than the analyst's 10,000; own seeds).
"""
import json
import os

import numpy as np
import pandas as pd
from scipy.linalg import qr

from rt02_features import phi, shift_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
N = 338
QS = list(range(20, 121))


def bases():
    Qs, dims = [], []
    for q in QS:
        A = shift_matrix(q, N)
        Q, Rm, _ = qr(A, mode="economic", pivoting=True)
        r = int(np.sum(np.abs(np.diag(Rm)) > 1e-9 * abs(Rm[0, 0])))
        assert r == phi(q), (q, r, phi(q))
        Qs.append(Q[:, :r])
        dims.append(r)
    return np.hstack(Qs), np.array(dims)


BIG, DIMS = bases()
EDGES = np.r_[0, np.cumsum(DIMS)]


def spec(X):
    X = X - X.mean(0, keepdims=True)
    var = (X ** 2).sum(0) / (N - 1)
    E = np.add.reduceat((BIG.T @ X) ** 2, EDGES[:-1], axis=0)
    return E / (DIMS[:, None] * var[None, :])


def main():
    u = pd.read_csv(os.path.join(HERE, "rt01_units.tsv"), sep="\t")
    a2 = u[(u.gene == "COL1A2") & (u.phase == 0) & (u.pos == 1)]
    sites = np.array(sorted(a2.triplet.unique()))
    marks = np.array(sorted(a2.loc[a2.leth_spec_plp == 1, "triplet"].unique()))
    x = np.zeros(N)
    x[marks - 1] = 1
    s = spec(x[:, None])[:, 0]
    T, qhat = float(s.max()), QS[int(s.argmax())]
    rng = np.random.default_rng(3131)
    Xa = np.zeros((N, 2000))
    for j in range(2000):
        Xa[rng.choice(sites, len(marks), replace=False) - 1, j] = 1
    rng = np.random.default_rng(3232)
    Xb = np.zeros((N, 2000))
    for j in range(2000):
        xr = np.roll(x, rng.integers(0, N))
        bl = [xr[i:i + 10] for i in range(0, N, 10)]
        Xb[:, j] = np.concatenate([bl[i] for i in rng.permutation(len(bl))])
    Ta, Tb = spec(Xa).max(0), spec(Xb).max(0)
    # DFT counterpart (fundamental at 1/q)
    t = np.arange(N)
    xc = x - x.mean()
    sd = np.abs(np.exp(-2j * np.pi * np.outer(1.0 / np.array(QS), t)) @ xc) ** 2 / N / ((xc @ xc) / (N - 1))
    # low-frequency share (periods 338, 169)
    P = np.abs(np.fft.rfft(xc)) ** 2
    lowshare = float(P[1:3].sum() / P[1:].sum())
    an = json.load(open(os.path.join(HERE, "..", "tables", "p3_h3.json")))["primary"]
    out = {"n_sites": int(len(sites)), "n_marks": int(len(marks)), "T_mine": T, "argmax_q_mine": qhat,
           "T_analyst": an["T_ramanujan"], "argmax_q_analyst": an["argmax_q"],
           "max_abs_diff_spectrum_vs_analyst": float(max(abs(s[i] - an["spectrum"][str(q)]) for i, q in enumerate(QS))),
           "p_relabel_mine_2000": float((1 + (Ta >= T).sum()) / 2001), "p_relabel_analyst": an["p_relabel"],
           "p_block_mine_2000": float((1 + (Tb >= T).sum()) / 2001), "p_block_analyst": an["p_block"],
           "null_relabel_q95_mine": float(np.percentile(Ta, 95)), "null_relabel_q95_analyst": an["null_relabel_T_q95"],
           "T_dft_mine": float(sd.max()), "argmax_q_dft_mine": QS[int(sd.argmax())], "T_dft_analyst": an["T_dft"],
           "low_frequency_share_mine": lowshare,
           "marks_by_quarter": np.bincount((marks - 1) // 85, minlength=4).tolist(),
           "p_lower_tail_relabel": float((1 + (Ta <= T).sum()) / 2001)}
    json.dump(out, open(os.path.join(HERE, "rt07_h3.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
