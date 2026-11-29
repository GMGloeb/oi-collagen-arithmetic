"""P4 exploratory lane (ledger E1–E10). Each test's prediction is written in the ledger before this runs.

Holdout rule: an exploratory result is taken to the holdout once, only if its development 95% CI excludes 0 in the
predicted direction (site-level classifiers) or its development test has p < 0.05 (E4). Whole-sequence spectral tests
(E5, E6, E10) are not holdout-testable and are labelled hypothesis-generating.
"""
from __future__ import annotations

import json
import os
import sys
from math import gcd

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.ndimage import gaussian_filter1d
from scipy.stats import fisher_exact

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import features as F  # noqa: E402
import modeling as M  # noqa: E402
import ramanujan as R  # noqa: E402
from p3_confirm import scheme_labels  # noqa: E402

BASE = F.baseline_columns()


def add_explore_features(sf: pd.DataFrame) -> pd.DataFrame:
    sf = sf.copy()
    # E1: entropy of the X/Y alphabet and proline density in the 36-residue window (same window as F1)
    ent, pro = {}, {}
    for g in C.GENES:
        s = C.helix_seq(g)
        for t in range(1, C.N_TRIPLETS + 1):
            lo, hi, _ = F.window_bounds(t, 12)
            xy = [s[i] for i in range(lo, hi) if (i % 3) != 0]
            vals, cnt = np.unique(xy, return_counts=True)
            p = cnt / cnt.sum()
            ent[(g, t)] = float(-(p * np.log2(p)).sum())
            pro[(g, t)] = float(np.mean([a == "P" for a in xy]))
    sf["xy_entropy_w36"] = [ent[(g, t)] for g, t in zip(sf.gene, sf.triplet)]
    sf["pro_density_w36"] = [pro[(g, t)] for g, t in zip(sf.gene, sf.triplet)]
    # E2: distance to UniProt-annotated functional sites (helix numbering)
    sites = functional_sites()
    d = []
    for g, hp in zip(sf.gene, sf.helix_pos):
        d.append(min(abs(hp - x) for x in sites[g]) if sites[g] else 1014)
    sf["fs_logdist"] = np.log1p(d)
    sf["fs_within30"] = (np.array(d) <= 30).astype(float)
    return sf


def functional_sites():
    hc = C.helix_coords()
    out = {}
    for g in C.GENES:
        with open(os.path.join(C.RAW, f"uniprot_{C.UNIPROT[g]}.json"), encoding="utf-8") as f:
            feats = json.load(f)["features"]
        h0 = hc[g]["helix_start"]
        pts = []
        for ft in feats:
            s, e = ft["location"]["start"]["value"], ft["location"]["end"]["value"]
            desc = ft.get("description", "")
            keep = (ft["type"] == "Site" and "collagenase" in desc) or \
                   (ft["type"] == "Motif" and "Cell attachment" in desc) or \
                   (ft["type"] == "Glycosylation" and "hydroxylysine" in desc)
            if keep:
                mid = (s + e) / 2 - h0 + 1
                if 1 <= mid <= 1014:
                    pts.append(mid)
        out[g] = sorted(set(pts))
    return out


def cv_delta(sf, scheme, a_cols, b_cols, label):
    lab = scheme_labels(sf, scheme)
    d = sf[(~sf.holdout) & (lab >= 0)].reset_index(drop=True)
    y = scheme_labels(d, scheme).to_numpy()
    PA = M.cv_predict(d, a_cols, y)
    PB = M.cv_predict(d, b_cols, y)
    boot = M.bootstrap_indices(d)
    r = M.delta_auc(y, PA, PB, boot)
    r["auroc_a"] = float(np.mean(M.auc_rows(y, PA)))
    r["auroc_b"] = float(np.mean(M.auc_rows(y, PB)))
    r["label"] = label
    print(f"  {label}: Δ {r['delta']:+.4f} [{r['ci_lo']:+.4f}, {r['ci_hi']:+.4f}]  ({r['auroc_a']:.4f} vs {r['auroc_b']:.4f})",
          flush=True)
    return r


def holdout_delta(sf, scheme, a_cols, b_cols):
    lab = scheme_labels(sf, scheme)
    dev = sf[(~sf.holdout) & (lab >= 0)].reset_index(drop=True)
    ho = sf[sf.holdout & (lab >= 0)].reset_index(drop=True)
    ydev, yho = scheme_labels(dev, scheme).to_numpy(), scheme_labels(ho, scheme).to_numpy()
    pa = M.predict(M.fit_full(dev, a_cols, ydev), ho, a_cols)
    pb = M.predict(M.fit_full(dev, b_cols, ydev), ho, b_cols)
    r = M.delta_auc(yho, pa[None, :], pb[None, :], M.bootstrap_indices(ho, seed=11))
    return r


def e3_gradient(sf):
    out = {}
    d = sf[(~sf.holdout) & sf.cls.isin(["POS_only", "POP_only"])].copy()
    d["y"] = (d.cls == "POS_only").astype(int)
    d["pos500_a1"] = (d.helix_pos / 500.0) * (1 - d.chain_a2)
    d["pos500_a2"] = (d.helix_pos / 500.0) * d.chain_a2
    X = sm.add_constant(d[BASE["B0"] + ["pos500_a1", "pos500_a2"]])
    fit = sm.GLM(d.y, X, family=sm.families.Binomial()).fit(cov_type="cluster",
                                                              cov_kwds={"groups": pd.factorize(d.block_id)[0]})
    for c in ("pos500_a1", "pos500_a2"):
        b, se = fit.params[c], fit.bse[c]
        out[f"POSvsPOP_OR_per500_{c[-2:]}"] = {"OR": float(np.exp(b)), "ci95": [float(np.exp(b - 1.96 * se)),
                                                                                 float(np.exp(b + 1.96 * se))],
                                               "p": float(fit.pvalues[c])}
    # lethal-specific among α1 POS (dev): linear gradient vs Marini regions, block-CV log-loss
    a1 = sf[(~sf.holdout) & (sf.gene == "COL1A1") & sf.pos_any].reset_index(drop=True)
    y = a1.lethal_specific_plp.astype(int).to_numpy()
    a1["pos_lin"] = a1.helix_pos / 1014.0
    lin = M.cv_predict(a1, BASE["B0"][1:] + ["pos_lin"], y)
    reg = M.cv_predict(a1, BASE["B0"][1:] + list(F.MARINI_A1), y)
    ll_lin = np.mean([M.logloss(y, lin[r]) for r in range(lin.shape[0])])
    ll_reg = np.mean([M.logloss(y, reg[r]) for r in range(reg.shape[0])])
    out["a1_lethal_linear_vs_regions"] = {"n": int(len(y)), "n_lethal": int(y.sum()), "logloss_linear": float(ll_lin),
                                          "logloss_regions": float(ll_reg), "auroc_linear": float(np.mean(M.auc_rows(y, lin))),
                                          "auroc_regions": float(np.mean(M.auc_rows(y, reg)))}
    X = sm.add_constant(a1[["pos_lin"]])
    f2 = sm.GLM(y, X, family=sm.families.Binomial()).fit(cov_type="cluster",
                                                          cov_kwds={"groups": pd.factorize(a1.block_id)[0]})
    out["a1_lethal_OR_full_helix"] = {"OR": float(np.exp(f2.params["pos_lin"])),
                                      "ci95": [float(np.exp(f2.params["pos_lin"] - 1.96 * f2.bse["pos_lin"])),
                                               float(np.exp(f2.params["pos_lin"] + 1.96 * f2.bse["pos_lin"]))]}
    return out


def e4_popgen(sf, split="dev"):
    m = sf.holdout if split == "holdout" else ~sf.holdout
    pop = sf[m & sf.cls.isin(["POP_only", "overlap"])].copy()
    pop["small"] = pop.alt_aa.isin(["A", "S"])
    pop["ac2"] = pop.ac >= 2
    tab = pd.crosstab(pop.small, pop.ac2)
    a = int(((pop.small) & pop.ac2).sum()); b = int(((pop.small) & ~pop.ac2).sum())
    c = int(((~pop.small) & pop.ac2).sum()); d = int(((~pop.small) & ~pop.ac2).sum())
    orr, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    res = {"split": split, "small_ac2": a, "small_ac1": b, "other_ac2": c, "other_ac1": d,
           "prop_small": a / (a + b) if a + b else np.nan, "prop_other": c / (c + d) if c + d else np.nan,
           "diff": (a / (a + b) - c / (c + d)) if (a + b) and (c + d) else np.nan, "OR": float(orr), "p_one_sided": float(p)}
    strat = {}
    for ts in (0, 1):
        q = pop[pop.ts == ts]
        strat[f"ts={ts}"] = {"small": [int((q.small & q.ac2).sum()), int(q.small.sum())],
                             "other": [int((~q.small & q.ac2).sum()), int((~q.small).sum())]}
    res["by_transition"] = strat
    res["crosstab"] = tab.to_dict()
    return res


def e5_point_process(u, n_null=10000, seed=51):
    a2 = u[(u.gene == "COL1A2") & (u.triplet_phase == 0) & u.pos_any]
    sites = np.array(sorted(a2.triplet.unique()))
    marks = np.array(sorted(a2.loc[a2.lethal_specific_plp, "triplet"].unique()))

    def stats(m):
        g = np.diff(np.sort(m))
        cv = g.std(ddof=1) / g.mean()
        counts = np.bincount((np.sort(m) - 1) // 10, minlength=34)
        di = counts.var(ddof=1) / counts.mean()
        return cv, di

    cv0, di0 = stats(marks)
    rng = np.random.default_rng(seed)
    null = np.array([stats(rng.choice(sites, size=len(marks), replace=False)) for _ in range(n_null)])
    return {"n_marks": int(len(marks)), "gap_cv": float(cv0), "dispersion_index_10trip": float(di0),
            "null_gap_cv_mean": float(null[:, 0].mean()), "p_gap_cv": float((1 + (null[:, 0] >= cv0).sum()) / (1 + n_null)),
            "null_di_mean": float(null[:, 1].mean()), "p_di": float((1 + (null[:, 1] >= di0).sum()) / (1 + n_null))}


def e6_lag78(sf, sigma=5, n_null=2000, seed=61):
    out = {}
    d = sf[(~sf.holdout) & sf.cls.isin(["POS_only", "POP_only"])]
    for g in C.GENES:
        x = d[d.gene == g]
        npos = np.bincount(x[x.cls == "POS_only"].triplet - 1, minlength=338).astype(float)
        npop = np.bincount(x[x.cls == "POP_only"].triplet - 1, minlength=338).astype(float)
        hold = np.zeros(338, bool)
        for b in C.holdout_blocks()[g]:
            hold[b * 10: min(b * 10 + 10, 338)] = True
        sp, so = gaussian_filter1d(npos, sigma, mode="nearest"), gaussian_filter1d(npop, sigma, mode="nearest")
        L = np.log((sp + 0.5) / (so + 0.5))
        L = L - np.polyval(np.polyfit(np.arange(338), L, 3), np.arange(338))  # remove large-scale trend
        idx = np.arange(338 - 78)
        ok = ~hold[idx] & ~hold[idx + 78]

        def corr_with(b):
            return float(np.corrcoef(L[idx][ok], b[idx + 78][ok])[0, 1])

        r = corr_with(L)
        rng = np.random.default_rng(seed)
        null = np.array([corr_with(np.roll(L, int(s))) for s in rng.integers(20, 318, size=n_null)])
        out[g] = {"r_lag78": r, "null_mean": float(null.mean()), "p_two_sided": float((1 + (np.abs(null) >= abs(r)).sum()) / (1 + n_null))}
    return out


def e7_three_gap():
    out = {}
    for name, p in (("234", 234.0), ("233", 233.0), ("232.3", 232.3)):
        ph = np.sort(np.mod(3 * np.arange(338) / p, 1.0))
        gaps = np.diff(np.concatenate([ph, [ph[0] + 1]]))
        distinct = np.unique(np.round(gaps, 9))
        out[name] = {"n_distinct_gaps": int(len(distinct)), "max_gap": float(gaps.max()), "min_gap": float(gaps.min()),
                     "distinct_values": [float(v) for v in distinct[:5]], "n_distinct_phases": int(len(np.unique(np.round(ph, 9))))}
    return out


def e10_f3_spectra(sf, n_null=10000, seed=101):
    QS = np.arange(20, 121)
    out = {}
    d = sf[(~sf.holdout) & sf.cls.isin(["POS_only", "POP_only"])]
    Bs = [R.subspace_basis(int(q), 338) for q in QS]
    dims = np.array([b.shape[1] for b in Bs])
    BIG = np.hstack(Bs)
    edges = np.concatenate([[0], np.cumsum(dims)])

    def spec(X):
        X = X - X.mean(axis=0, keepdims=True)
        var = (X ** 2).sum(axis=0) / 337
        E = np.add.reduceat((BIG.T @ X) ** 2, edges[:-1], axis=0)
        return E / (dims[:, None] * var)

    for g in C.GENES:
        x = d[d.gene == g]
        sites = np.array(sorted(x.triplet.unique()))
        marks = np.array(sorted(x[x.cls == "POP_only"].triplet.unique()))
        v = np.zeros(338)
        v[marks - 1] = 1
        o = spec(v[:, None])[:, 0]
        rng = np.random.default_rng(seed)
        X = np.zeros((338, n_null))
        for j in range(n_null):
            X[rng.choice(sites, size=len(marks), replace=False) - 1, j] = 1
        T = np.concatenate([spec(X[:, i:i + 1000]).max(axis=0) for i in range(0, n_null, 1000)])
        out[g] = {"signal": "POP-only indicator among dev POS/POP triplets", "n_marks": int(len(marks)),
                  "T": float(o.max()), "argmax_q": int(QS[o.argmax()]), "p_relabel": float((1 + (T >= o.max()).sum()) / (1 + n_null))}
    return out


def main():
    sf = pd.read_csv(os.path.join(C.TABLES, "site_features.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    for c in ("holdout", "pos_any", "pos_crit", "lethal_specific_plp", "lethal_any_plp"):
        sf[c] = sf[c].astype(str).str.lower().map({"true": True, "false": False})
    sf = add_explore_features(sf)
    res = {}
    print("E1 entropy/proline density", flush=True)
    res["E1"] = cv_delta(sf, "primary", BASE["B2"] + ["xy_entropy_w36", "pro_density_w36"], BASE["B2"], "B2+entropy vs B2")
    print("E2 functional-site distance", flush=True)
    res["E2"] = cv_delta(sf, "primary", BASE["B2"] + ["fs_logdist", "fs_within30"], BASE["B2"], "B2+fsdist vs B2")
    res["E2"]["sites_helix_numbering"] = functional_sites()
    print("E8 F1/F2 over B0", flush=True)
    res["E8a"] = cv_delta(sf, "primary", BASE["B0"] + F.F1_PRIMARY, BASE["B0"], "B0+F1 vs B0")
    res["E8b"] = cv_delta(sf, "primary", BASE["B0"] + F.F2_PRIMARY, BASE["B0"], "B0+F2 vs B0")
    print("E9 F1 robustness", flush=True)
    res["E9"] = {}
    for enc_set, w in ((("kd", "vol"), 36), (("pro", "charge"), 18), (("pro", "charge"), 72)):
        cols = [f"f1_{e}_w{w}_q{q}" for e in enc_set for q in (3, 6, 9)]
        res["E9"][f"{'+'.join(enc_set)}_w{w}"] = cv_delta(sf, "primary", BASE["B2"] + cols, BASE["B2"],
                                                          f"B2+F1[{'+'.join(enc_set)},w{w}] vs B2")
    print("E3 gradient", flush=True)
    res["E3"] = e3_gradient(sf)
    print("E4 popgen", flush=True)
    res["E4"] = e4_popgen(sf, "dev")
    print("E5 point process", flush=True)
    res["E5"] = e5_point_process(C.build_units())
    print("E6 lag 78", flush=True)
    res["E6"] = e6_lag78(sf)
    res["E7"] = e7_three_gap()
    print("E10 F3 spectra", flush=True)
    res["E10"] = e10_f3_spectra(sf)
    # holdout, once, for exploratory positives
    res["holdout"] = {}
    for k in ("E1", "E2", "E8a", "E8b"):
        if res[k]["ci_lo"] > 0:
            a = {"E1": BASE["B2"] + ["xy_entropy_w36", "pro_density_w36"], "E2": BASE["B2"] + ["fs_logdist", "fs_within30"],
                 "E8a": BASE["B0"] + F.F1_PRIMARY, "E8b": BASE["B0"] + F.F2_PRIMARY}[k]
            b = BASE["B2"] if k in ("E1", "E2") else BASE["B0"]
            res["holdout"][k] = holdout_delta(sf, "primary", a, b)
    for k, v in res["E9"].items():
        if v["ci_lo"] > 0:
            enc_set, w = k.split("_w")
            cols = [f"f1_{e}_w{w}_q{q}" for e in enc_set.split("+") for q in (3, 6, 9)]
            res["holdout"][f"E9_{k}"] = holdout_delta(sf, "primary", BASE["B2"] + cols, BASE["B2"])
    if res["E4"]["p_one_sided"] < 0.05:
        res["holdout"]["E4"] = e4_popgen(sf, "holdout")
    with open(os.path.join(C.TABLES, "p4_explore.json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
    print(json.dumps({k: v for k, v in res.items() if k not in ("E1", "E2", "E8a", "E8b", "E9")}, indent=1, default=float))


if __name__ == "__main__":
    main()
