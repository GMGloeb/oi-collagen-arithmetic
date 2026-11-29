"""P3 / H3: Ramanujan period spectrum of α2(I) lethal-tag positions (prereg.md §7), plus sensitivity marks."""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import ramanujan as R  # noqa: E402

QS = np.arange(20, 121)
N = C.N_TRIPLETS
N_NULL = 10000
N_BOOT = 2000


def stacked_bases():
    Bs = [R.subspace_basis(int(q), N) for q in QS]
    dims = np.array([b.shape[1] for b in Bs])
    return np.hstack(Bs), dims


BIG, DIMS = stacked_bases()
EDGES = np.concatenate([[0], np.cumsum(DIMS)])


def spectrum(X: np.ndarray) -> np.ndarray:
    """Normalised Ramanujan energies for columns of X (N x m): returns (len(QS), m)."""
    X = X - X.mean(axis=0, keepdims=True)
    var = (X ** 2).sum(axis=0) / (N - 1)
    Cf = BIG.T @ X
    E = np.add.reduceat(Cf ** 2, EDGES[:-1], axis=0)
    return E / (DIMS[:, None] * np.where(var > 0, var, np.nan))


def dft_spectrum(X: np.ndarray) -> np.ndarray:
    X = X - X.mean(axis=0, keepdims=True)
    var = (X ** 2).sum(axis=0) / (N - 1)
    t = np.arange(N)
    Em = np.exp(-2j * np.pi * np.outer(1.0 / QS, t))
    return np.abs(Em @ X) ** 2 / N / np.where(var > 0, var, np.nan)


def chunked(fn, X, size=1000):
    return np.hstack([fn(X[:, i:i + size]) for i in range(0, X.shape[1], size)])


def null_relabel(sites, k, rng, n):
    X = np.zeros((N, n))
    for j in range(n):
        X[rng.choice(sites, size=k, replace=False) - 1, j] = 1
    return X


def null_block(x, rng, n, b=10):
    X = np.zeros((N, n))
    starts = list(range(0, N, b))
    for j in range(n):
        xr = np.roll(x, rng.integers(0, N))
        blocks = [xr[s:s + b] for s in starts]
        order = rng.permutation(len(blocks))
        X[:, j] = np.concatenate([blocks[i] for i in order])
    return X


def analyse(units, mark, site_mask_col, label, seeds=(31, 32, 33)):
    a2 = units[(units.gene == "COL1A2") & (units.triplet_phase == 0) & units[site_mask_col]].copy()
    sites = np.array(sorted(a2.triplet.unique()))
    lethal_trip = np.array(sorted(a2.loc[a2[mark], "triplet"].unique()))
    x = np.zeros(N)
    x[lethal_trip - 1] = 1
    obs = spectrum(x[:, None])[:, 0]
    obs_dft = dft_spectrum(x[:, None])[:, 0]
    T, T_dft = np.nanmax(obs), np.nanmax(obs_dft)
    qhat, qhat_dft = int(QS[np.nanargmax(obs)]), int(QS[np.nanargmax(obs_dft)])
    rng = np.random.default_rng(seeds[0])
    Xa = null_relabel(sites, len(lethal_trip), rng, N_NULL)
    rng = np.random.default_rng(seeds[1])
    Xb = null_block(x, rng, N_NULL)
    na = chunked(spectrum, Xa)
    nb = chunked(spectrum, Xb)
    na_d = chunked(dft_spectrum, Xa)
    nb_d = chunked(dft_spectrum, Xb)
    Ta, Tb = np.nanmax(na, axis=0), np.nanmax(nb, axis=0)
    Ta_d, Tb_d = np.nanmax(na_d, axis=0), np.nanmax(nb_d, axis=0)
    pa = (1 + np.sum(Ta >= T)) / (1 + N_NULL)
    pb = (1 + np.sum(Tb >= T)) / (1 + N_NULL)
    pa_d = (1 + np.sum(Ta_d >= T_dft)) / (1 + N_NULL)
    pb_d = (1 + np.sum(Tb_d >= T_dft)) / (1 + N_NULL)
    # bootstrap arg-max over units
    rng = np.random.default_rng(seeds[2])
    a2r = a2.reset_index(drop=True)
    trip = a2r.triplet.to_numpy()
    mk = a2r[mark].to_numpy()
    XB = np.zeros((N, N_BOOT))
    for j in range(N_BOOT):
        ix = rng.integers(0, len(a2r), size=len(a2r))
        tt = np.unique(trip[ix][mk[ix]])
        XB[tt - 1, j] = 1
    sb = chunked(spectrum, XB)
    qb = QS[np.nanargmax(np.nan_to_num(sb, nan=-1), axis=0)]
    lo, hi = np.percentile(qb, [2.5, 97.5])
    near = min(range(1, 5), key=lambda k: abs(qhat - 78 / k))
    # pointwise per-q null quantiles for the figure
    out = {
        "label": label, "mark": mark, "n_sites": int(len(sites)), "n_marked_triplets": int(len(lethal_trip)),
        "T_ramanujan": float(T), "argmax_q": qhat, "p_relabel": float(pa), "p_block": float(pb),
        "supported": bool(pa < 0.05 and pb < 0.05),
        "argmax_boot_ci95": [float(lo), float(hi)], "argmax_boot_mode": int(np.bincount(qb).argmax()),
        "ratio_to_78": qhat / 78, "nearest_78_over_k": {"k": near, "value": 78 / near},
        "T_dft": float(T_dft), "argmax_q_dft": qhat_dft, "p_relabel_dft": float(pa_d), "p_block_dft": float(pb_d),
        "spectrum": {int(q): float(v) for q, v in zip(QS, obs)},
        "null_relabel_q95_pointwise": {int(q): float(v) for q, v in zip(QS, np.nanpercentile(na, 95, axis=1))},
        "null_block_q95_pointwise": {int(q): float(v) for q, v in zip(QS, np.nanpercentile(nb, 95, axis=1))},
        "null_relabel_T_q95": float(np.percentile(Ta, 95)), "null_block_T_q95": float(np.percentile(Tb, 95)),
    }
    return out


def method_checks(u, seed=34):
    """Post-hoc (after seeing H3): (i) power check with synthetic period-39/26 marks on the observed α2 sites;
    (ii) why T sits in the lower tail: low-frequency (periods 338, 169 triplets) share vs random labelling."""
    a2 = u[(u.gene == "COL1A2") & (u.triplet_phase == 0) & u.pos_any]
    sites = np.array(sorted(a2.triplet.unique()))
    marks = np.array(sorted(a2.loc[a2.lethal_specific_plp, "triplet"].unique()))
    out = {}
    for per in (39, 26):
        tri = np.array([t for t in sites if (t % per) in (0, 1, 2)])
        z = np.zeros(N)
        z[tri - 1] = 1
        sp = spectrum(z[:, None])[:, 0]
        out[f"synthetic_period_{per}"] = {"n_marks": int(len(tri)), "T": float(np.nanmax(sp)),
                                          "argmax_q": int(QS[np.nanargmax(sp)])}

    def lowfrac(v):
        v = v - v.mean()
        P = np.abs(np.fft.rfft(v)) ** 2
        P[0] = 0
        return float(P[1:3].sum() / P.sum())

    x = np.zeros(N)
    x[marks - 1] = 1
    rng = np.random.default_rng(seed)
    null = []
    for _ in range(N_NULL):
        z = np.zeros(N)
        z[rng.choice(sites, len(marks), replace=False) - 1] = 1
        null.append(lowfrac(z))
    null = np.array(null)
    out["low_frequency_share"] = {"observed": lowfrac(x), "null_mean": float(null.mean()),
                                  "p_upper": float((1 + (null >= lowfrac(x)).sum()) / (1 + N_NULL))}
    out["marks_by_helix_quarter"] = np.bincount((marks - 1) // 85, minlength=4).tolist()
    out["pos_sites_by_helix_quarter"] = np.bincount((sites - 1) // 85, minlength=4).tolist()
    return out


def main():
    u = C.build_units()
    u["clinvar_any"] = u.in_clinvar
    res = {
        "primary": analyse(u, "lethal_specific_plp", "pos_any", "lethal_specific on P/LP rows; sites = α2 POS triplets"),
        "sens_lethal_any": analyse(u, "lethal_any_plp", "pos_any", "lethal_any on P/LP rows"),
        "sens_allsig": analyse(u, "lethal_specific_allsig", "clinvar_any",
                               "lethal_specific on any ClinVar row; sites = α2 ClinVar triplets"),
    }
    res["checks"] = method_checks(u)
    with open(os.path.join(C.TABLES, "p3_h3.json"), "w") as f:
        json.dump(res, f, indent=1)
    for k, v in res.items():
        if k == "checks":
            print(k, v)
            continue
        print(k, {kk: v[kk] for kk in ("n_sites", "n_marked_triplets", "T_ramanujan", "argmax_q", "p_relabel", "p_block",
                                        "supported", "argmax_boot_ci95", "T_dft", "argmax_q_dft", "p_relabel_dft",
                                        "p_block_dft", "null_relabel_T_q95", "null_block_T_q95")})


if __name__ == "__main__":
    main()
