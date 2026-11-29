"""P1 positive controls PC1-PC3 as fixed in results/pc_spec.md."""
from __future__ import annotations

import json
import os
import sys
from math import gcd

import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import ramanujan as R  # noqa: E402
from features import WINDOWS, window_bounds  # noqa: E402

N_PERM = 2000
PERIODS = list(range(230, 237))
SCAN = list(range(150, 321))


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def nested_basis(p, N):
    Bs = [R.subspace_basis(d, N) for d in divisors(p) if d not in (1, 3)]
    M = np.column_stack(Bs)
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    r = int((s > 1e-8 * s[0]).sum())
    return U[:, :r]


def stat_all(x, periods, enc, cache):
    x = x - x.mean()
    N = len(x)
    var = float(x @ x) / (N - 1)
    n = np.arange(N)
    out = {}
    for p in periods:
        if ("S", p) not in cache:
            cache[("S", p)] = R.subspace_basis(p, N)
            cache[("N", p)] = nested_basis(p, N)
            cache[("E", p)] = np.exp(-2j * np.pi * np.outer(np.arange(1, 13), n) / p)
        B = cache[("S", p)]
        c = B.T @ x
        r1 = float(c @ c) / (B.shape[1] * var)
        Bn = cache[("N", p)]
        cn = Bn.T @ x
        r2 = float(cn @ cn) / (Bn.shape[1] * var)
        E = cache[("E", p)]
        z = np.abs(E @ x) ** 2 / N
        f1, f2 = float(z[0]), float(z.sum())
        lag = int(round(p))
        prod = float(x[:-lag] @ x[lag:])
        L = -prod if enc == "charge" else prod
        out[p] = {"R1": r1, "R2": r2, "F1": f1, "F2": f2, "L": L}
    return out


def permute_xy(seq, rng):
    trip = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    xy = [t[1:] for t in trip]
    idx = rng.permutation(len(xy))
    return "".join("G" + xy[i] for i in idx)


def pc1():
    res = {}
    for g in C.GENES:
        s = C.helix_seq(g)
        x = C.encode(s, "gly")
        full = R.energy_shares(x, [3])[3]
        mins = {}
        for W in WINDOWS:
            m = 1.0
            for t in range(1, C.N_TRIPLETS + 1):
                lo, hi, _ = window_bounds(t, W)
                m = min(m, R.energy_shares(x[lo:hi], [3])[3])
            mins[f"w{3 * W}"] = m
        # spectrum of full helix for the figure
        spec = R.energy_shares(x, range(1, 25))
        # diagnosis (amendment A1 in pc_spec.md): glycines at X/Y positions break exact period 3
        xy = [i + 1 for i, a in enumerate(s) if a == "G" and i % 3 != 0]
        lat = np.zeros(C.HELIX_LEN)
        lat[0::3] = 1.0
        lat_full = R.energy_shares(lat, [3])[3]
        lat_min = 1.0
        max_dft_diff = 0.0
        for W in WINDOWS:
            for t in range(1, C.N_TRIPLETS + 1):
                lo, hi, _ = window_bounds(t, W)
                lat_min = min(lat_min, R.energy_shares(lat[lo:hi], [3])[3])
                v = x[lo:hi] - x[lo:hi].mean()
                X = np.fft.fft(v)
                n = len(v)
                d = (abs(X[n // 3]) ** 2 + abs(X[2 * n // 3]) ** 2) / np.sum(abs(X) ** 2)
                max_dft_diff = max(max_dft_diff, abs(d - R.energy_shares(x[lo:hi], [3])[3]))
        res[g] = {"full_helix_q3_share": full, "min_window_q3_share": mins,
                  "full_spectrum": {int(k): float(v) for k, v in spec.items()},
                  "xy_glycine_helix_pos": xy, "lattice_full_q3_share": lat_full, "lattice_min_window_q3_share": lat_min,
                  "max_abs_diff_ramanujan_vs_fft_windows": max_dft_diff}
    res["dft_equivalence_max_abs_err"] = R.check_dft_equivalence()
    res["orthogonality_N36_divisors"] = R.check_orthogonality(36, [2, 3, 4, 6, 9, 12, 18])
    res["pass_literal"] = all(res[g]["full_helix_q3_share"] >= 0.99 and
                              min(res[g]["min_window_q3_share"].values()) >= 0.99 for g in C.GENES)
    res["pass_implementation"] = all(res[g]["lattice_full_q3_share"] >= 0.99 and
                                     res[g]["lattice_min_window_q3_share"] >= 0.99 and
                                     res[g]["max_abs_diff_ramanujan_vs_fft_windows"] < 1e-9 for g in C.GENES) \
        and res["dft_equivalence_max_abs_err"] < 1e-9
    res["pass"] = res["pass_implementation"]
    return res


def principal_angle_cos(p1, p2, N):
    A, B = R.subspace_basis(p1, N), R.subspace_basis(p2, N)
    s = np.linalg.svd(A.T @ B, compute_uv=False)
    return float(s.max()), float(np.mean(s ** 2))


def pc2():
    res = {"periods": PERIODS, "n_perm": N_PERM}
    scan = {}
    for ci, g in enumerate(C.GENES):
        s = C.helix_seq(g)
        rng = np.random.default_rng(1128 + ci)
        perms = [permute_xy(s, rng) for _ in range(N_PERM)]
        for enc in ("charge", "kd"):
            cache = {}
            obs = stat_all(C.encode(s, enc), PERIODS, enc, cache)
            null = [stat_all(C.encode(ps, enc), PERIODS, enc, cache) for ps in perms]
            key = f"{g}_{enc}"
            res[key] = {}
            for m in ("R1", "R2", "F1", "F2", "L"):
                o = max(obs[p][m] for p in PERIODS)
                arg = max(PERIODS, key=lambda p: obs[p][m])
                nm = np.array([max(n[p][m] for p in PERIODS) for n in null])
                pval = (1 + int((nm >= o).sum())) / (1 + N_PERM)
                o234 = obs[234][m]
                n234 = np.array([n[234][m] for n in null])
                p234 = (1 + int((n234 >= o234).sum())) / (1 + N_PERM)
                res[key][m] = {"obs_max": o, "argmax_p": arg, "null_q95": float(np.quantile(nm, 0.95)),
                               "p_value": pval, "obs_234": o234, "p_value_234": p234,
                               "obs_by_p": {p: obs[p][m] for p in PERIODS}}
            # broad scan for the figure (observed only; R1, F1, L)
            sc = stat_all(C.encode(s, enc), SCAN, enc, {})
            scan[key] = {p: {m: sc[p][m] for m in ("R1", "F1", "L")} for p in SCAN}
    passes = {}
    for m in ("R1", "R2", "F1", "F2", "L"):
        passes[m] = all(min(res[f"{g}_{e}"][m]["p_value"] for e in ("charge", "kd")) < 0.05 for g in C.GENES)
    res["pass_by_method"] = passes
    N = C.HELIX_LEN
    res["resolvability"] = {
        "dft_bin_width": 1 / N, "freq_spacing_230_236": 1 / 230 - 1 / 236,
        "ratio_bin_to_spacing": (1 / N) / (1 / 230 - 1 / 236),
        "cycles_in_helix_p234": N / 234,
        "dim_S_p": {p: R.totient(p) for p in PERIODS},
        "principal_cos_max_S234_S233": principal_angle_cos(234, 233, N)[0],
        "principal_cos_max_S234_S235": principal_angle_cos(234, 235, N)[0],
        "mean_cos2_S234_S233": principal_angle_cos(234, 233, N)[1],
    }
    return res, scan


def pc3(units):
    a1 = units[(units.gene == "COL1A1") & units.pos_any & (units.triplet_phase == 0)]
    out = {}
    for col in ("lethal_specific_plp", "lethal_any_plp"):
        r = {}
        for lab, m in (("1-200", a1.helix_pos <= 200), ("201-1014", a1.helix_pos > 200)):
            k, n = int(a1.loc[m, col].sum()), int(m.sum())
            lo, hi = proportion_confint(k, n, method="wilson")
            r[lab] = {"k": k, "n": n, "rate": k / n if n else np.nan, "ci95": [lo, hi]}
        r["pass"] = r["1-200"]["rate"] < 0.5 * r["201-1014"]["rate"]
        out[col] = r
    # 100-residue bins for the figure
    bins = np.arange(0, 1015, 100)
    a1b = pd.cut(a1.helix_pos, bins=list(bins) + [1014], include_lowest=True)
    out["by_100"] = a1.groupby(a1b, observed=False).lethal_specific_plp.agg(["sum", "size"]).reset_index().astype(str).to_dict("records")
    out["pass"] = out["lethal_specific_plp"]["pass"]
    return out


def main():
    units = C.build_units()
    res = {"PC1": pc1()}
    res["PC2"], scan = pc2()
    res["PC3"] = pc3(units)
    with open(os.path.join(C.TABLES, "p1_controls.json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
    with open(os.path.join(C.TABLES, "p1_pc2_scan.json"), "w") as f:
        json.dump(scan, f, default=float)
    summ = {"PC1_pass_literal": res["PC1"]["pass_literal"], "PC1_pass_implementation": res["PC1"]["pass_implementation"], "PC2_pass_by_method": res["PC2"]["pass_by_method"],
            "PC3_pass": res["PC3"]["pass"]}
    for k in [f"{g}_{e}" for g in C.GENES for e in ("charge", "kd")]:
        summ[k] = {m: (round(res["PC2"][k][m]["p_value"], 4), res["PC2"][k][m]["argmax_p"],
                       round(res["PC2"][k][m]["p_value_234"], 4)) for m in ("R1", "R2", "F1", "F2", "L")}
    summ["PC3"] = {c: {k: res["PC3"][c][k] for k in ("1-200", "201-1014")} for c in ("lethal_specific_plp", "lethal_any_plp")}
    summ["resolvability"] = res["PC2"]["resolvability"]
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    main()
