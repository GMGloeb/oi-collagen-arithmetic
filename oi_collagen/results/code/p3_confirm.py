"""P3 confirmatory analysis for H1 and H2 (prereg.md §5–8). Writes tables/p3_*.{json,tsv} and OOF predictions."""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import features as F  # noqa: E402
import modeling as M  # noqa: E402

BASE = F.baseline_columns()
F2_ALT = {"232.3": ["f2_sin_232.3", "f2_cos_232.3"], "233": ["f2_sin_233", "f2_cos_233"]}
FSETS_PRIMARY = {
    "B0": BASE["B0"], "B1": BASE["B1"], "B2": BASE["B2"], "B3": BASE["B3"],
    "B2+F1": BASE["B2"] + F.F1_PRIMARY, "B2+F2": BASE["B2"] + F.F2_PRIMARY,
    "B3+F1": BASE["B3"] + F.F1_PRIMARY, "B3+F2": BASE["B3"] + F.F2_PRIMARY,
    "B2+F2[p=232.3]": BASE["B2"] + F2_ALT["232.3"], "B2+F2[p=233]": BASE["B2"] + F2_ALT["233"],
    "B0+ts": BASE["B0"] + ["ts"],
}
FSETS_SENS = {k: FSETS_PRIMARY[k] for k in ("B2", "B2+F1", "B2+F2")}


def scheme_labels(df: pd.DataFrame, scheme: str) -> pd.Series:
    c = df.cls
    if scheme == "primary":
        lab = np.where(c == "POS_only", 1, np.where(c == "POP_only", 0, -1))
    elif scheme == "S1_crit":
        lab = np.where((c == "POS_only") & df.pos_crit, 1, np.where(c == "POP_only", 0, -1))
    elif scheme == "S2_overlap_POS":
        lab = np.where(c.isin(["POS_only", "overlap"]), 1, np.where(c == "POP_only", 0, -1))
    elif scheme == "S3_overlap_POP":
        lab = np.where(c == "POS_only", 1, np.where(c.isin(["POP_only", "overlap"]), 0, -1))
    elif scheme == "S4_ac2":
        lab = np.where(c == "POS_only", 1, np.where((c == "POP_only") & (df.ac >= 2), 0, -1))
    else:
        raise ValueError(scheme)
    return pd.Series(lab, index=df.index)


def run_scheme(sf, scheme, fsets, model, comparisons, boot_seed=M.BOOT_SEED):
    lab = scheme_labels(sf, scheme)
    d = sf[(~sf.holdout) & (lab >= 0)].reset_index(drop=True)
    y = scheme_labels(d, scheme).to_numpy()
    preds, summ = {}, {}
    for name, cols in fsets.items():
        t = time.time()
        P = M.cv_predict(d, cols, y, model)
        preds[name] = P
        summ[name] = M.summarize(y, P)
        print(f"  [{scheme}/{model}] {name:16s} AUROC {summ[name]['auroc']:.4f}  ({time.time() - t:.0f}s)", flush=True)
    boot = M.bootstrap_indices(d, seed=boot_seed)
    deltas = {}
    for a, b in comparisons:
        r = M.delta_auc(y, preds[a], preds[b], boot)
        r["d_logloss"] = M.delta_metric(y, preds[a], preds[b], boot, M.logloss)
        r["d_auprc_pop"] = M.delta_metric(y, preds[a], preds[b], boot, M.auprc_pop)
        deltas[f"{a} vs {b}"] = r
    return {"n_pos": int(y.sum()), "n_pop": int((y == 0).sum()), "metrics": summ, "deltas": deltas}, d, y, preds


def holdout_eval(sf, scheme, fsets, comparisons, model="lr"):
    lab = scheme_labels(sf, scheme)
    dev = sf[(~sf.holdout) & (lab >= 0)].reset_index(drop=True)
    ho = sf[sf.holdout & (lab >= 0)].reset_index(drop=True)
    ydev = scheme_labels(dev, scheme).to_numpy()
    yho = scheme_labels(ho, scheme).to_numpy()
    ph = {}
    coefs = {}
    for name, cols in fsets.items():
        m = M.fit_full(dev, cols, ydev, model)
        ph[name] = M.predict(m, ho, cols)
        if model == "lr":
            lr = m[-1]
            coefs[name] = {"C": float(lr.C_[0]), "coef_std": dict(zip(cols, map(float, lr.coef_[0])))}
    boot = M.bootstrap_indices(ho, n_boot=M.N_BOOT, seed=11)
    out = {"n_pos": int(yho.sum()), "n_pop": int((yho == 0).sum()),
           "auroc": {k: float(M.auc_rows(yho, v[None, :])[0]) for k, v in ph.items()}, "deltas": {}}
    for a, b in comparisons:
        r = M.delta_auc(yho, ph[a][None, :], ph[b][None, :], boot)
        out["deltas"][f"{a} vs {b}"] = r
    return out, coefs, ho, yho, ph


def main():
    t0 = time.time()
    sf = F.build_site_features()
    sf = sf[sf.triplet_phase == 0].reset_index(drop=True)
    sf.to_csv(os.path.join(C.TABLES, "site_features.tsv"), sep="\t", index=False)
    res = {}
    comps_primary = [("B2+F1", "B2"), ("B2+F2", "B2"), ("B3+F1", "B3"), ("B3+F2", "B3"), ("B3", "B2"), ("B1", "B0"),
                     ("B2", "B1"), ("B2+F2[p=232.3]", "B2"), ("B2+F2[p=233]", "B2"), ("B0+ts", "B0")]
    print("primary LR", flush=True)
    res["primary_lr"], d, y, preds = run_scheme(sf, "primary", FSETS_PRIMARY, "lr", comps_primary)
    np.savez_compressed(os.path.join(C.TABLES, "p3_oof_primary_lr.npz"), y=y, block_id=d.block_id.to_numpy(),
                        **{k.replace("+", "_").replace("[", "_").replace("]", "").replace("=", ""): v
                           for k, v in preds.items()})
    d[["gene", "protein_pos", "alt_aa", "helix_pos", "block_id", "cls"]].to_csv(
        os.path.join(C.TABLES, "p3_oof_primary_units.tsv"), sep="\t", index=False)
    # Holm across H1 and H2
    p = {"H1": res["primary_lr"]["deltas"]["B2+F1 vs B2"]["p_boot"],
         "H2": res["primary_lr"]["deltas"]["B2+F2 vs B2"]["p_boot"]}
    res["holm"] = M.holm(p)
    print("holdout", flush=True)
    res["holdout_lr"], coefs, ho, yho, ph = holdout_eval(
        sf, "primary", {k: FSETS_PRIMARY[k] for k in ("B0", "B1", "B2", "B3", "B2+F1", "B2+F2")},
        [("B2+F1", "B2"), ("B2+F2", "B2"), ("B3", "B2")])
    res["final_model_coefficients"] = coefs
    res["holdout_gbt"], _, _, _, _ = holdout_eval(sf, "primary", FSETS_SENS, [("B2+F1", "B2"), ("B2+F2", "B2")],
                                                   model="gbt")
    # verdicts
    verdict = {}
    for h, comp in (("H1", "B2+F1 vs B2"), ("H2", "B2+F2 vs B2")):
        dv = res["primary_lr"]["deltas"][comp]
        hv = res["holdout_lr"]["deltas"][comp]["delta"]
        verdict[h] = {"dev_delta": dv["delta"], "dev_ci": [dv["ci_lo"], dv["ci_hi"]], "p_boot": dv["p_boot"],
                      "p_holm": res["holm"][h], "holdout_delta": hv,
                      "success": bool(dv["ci_lo"] > 0 and hv > 0 and res["holm"][h] < 0.05)}
    res["verdict"] = verdict
    print(json.dumps(verdict, indent=1), flush=True)
    # sensitivity schemes
    comps_s = [("B2+F1", "B2"), ("B2+F2", "B2")]
    for sch in ("S1_crit", "S2_overlap_POS", "S3_overlap_POP", "S4_ac2"):
        print(sch, flush=True)
        res[sch], *_ = run_scheme(sf, sch, FSETS_SENS, "lr", comps_s)
    print("S5 GBT", flush=True)
    res["S5_gbt"], *_ = run_scheme(sf, "primary", FSETS_SENS, "gbt", comps_s)
    res["runtime_s"] = time.time() - t0
    with open(os.path.join(C.TABLES, "p3_results.json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
    # flat delta table
    rows = []
    for key in ("primary_lr", "S1_crit", "S2_overlap_POS", "S3_overlap_POP", "S4_ac2", "S5_gbt"):
        for comp, r in res[key]["deltas"].items():
            rows.append({"analysis": key, "comparison": comp, "n_pos": res[key]["n_pos"], "n_pop": res[key]["n_pop"],
                         "delta_auroc": r["delta"], "ci_lo": r["ci_lo"], "ci_hi": r["ci_hi"], "p_boot": r["p_boot"],
                         "d_logloss": r["d_logloss"]["delta"], "d_logloss_ci": f"[{r['d_logloss']['ci_lo']:.4f}, {r['d_logloss']['ci_hi']:.4f}]",
                         "d_auprc_pop": r["d_auprc_pop"]["delta"]})
    for key in ("holdout_lr", "holdout_gbt"):
        for comp, r in res[key]["deltas"].items():
            rows.append({"analysis": key, "comparison": comp, "n_pos": res[key]["n_pos"], "n_pop": res[key]["n_pop"],
                         "delta_auroc": r["delta"], "ci_lo": r["ci_lo"], "ci_hi": r["ci_hi"], "p_boot": r["p_boot"]})
    pd.DataFrame(rows).to_csv(os.path.join(C.TABLES, "p3_deltas.tsv"), sep="\t", index=False)
    mrows = []
    for key in ("primary_lr", "S1_crit", "S2_overlap_POS", "S3_overlap_POP", "S4_ac2", "S5_gbt"):
        for name, m in res[key]["metrics"].items():
            mrows.append({"analysis": key, "model": name, **m})
    pd.DataFrame(mrows).to_csv(os.path.join(C.TABLES, "p3_metrics.tsv"), sep="\t", index=False)
    print(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
