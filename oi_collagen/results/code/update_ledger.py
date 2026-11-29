"""Fill the result columns of results/idea_ledger.csv from the analysis outputs (predictions are never touched)."""
from __future__ import annotations

import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

LEDGER = os.path.join(C.RESULTS, "idea_ledger.csv")


def J(name):
    p = os.path.join(C.TABLES, name)
    return json.load(open(p)) if os.path.exists(p) else None


def ci(lo, hi, nd=3):
    return f"[{lo:+.{nd}f}, {hi:+.{nd}f}]"


def main():
    p0, p1, p3, h3, p4, ps = (J("p0_audit.json"), J("p1_controls.json"), J("p3_results.json"), J("p3_h3.json"),
                              J("p4_explore.json"), J("p4_period_scan.json"))
    rows = list(csv.DictReader(open(LEDGER, encoding="utf-8")))
    cols = list(rows[0].keys())
    R = {}
    if p1:
        pc1 = p1["PC1"]
        R["PC1"] = dict(result_summary=f"literal q3 share {pc1['COL1A1']['full_helix_q3_share']:.4f} (3 X/Y Gly per chain); "
                                       f"lattice {pc1['COL1A1']['lattice_full_q3_share']:.6f}; FFT agreement "
                                       f"{max(pc1[g]['max_abs_diff_ramanujan_vs_fft_windows'] for g in C.GENES):.1e}",
                        effect_size="", ci_95="", n_compared="2 helices x 3 windows x 338",
                        status="implementation passed; literal failed (biology)")
        pc2 = p1["PC2"]
        R["PC2"] = dict(result_summary="KD detected: nested-Ramanujan R2 p=" +
                        f"{pc2['COL1A1_kd']['R2']['p_value']:.4f}/{pc2['COL1A2_kd']['R2']['p_value']:.4f}, harmonic DFT F2 p="
                        f"{pc2['COL1A1_kd']['F2']['p_value']:.4f}/{pc2['COL1A2_kd']['F2']['p_value']:.4f} (a1/a2); charge not "
                        "detected by any statistic; periods 230-236 unresolvable",
                        n_compared="2,000 X/Y shuffles", status="passed (R2, F2); failed (R1, F1, L)")
        pc3 = p1["PC3"]["lethal_specific_plp"]
        R["PC3"] = dict(result_summary=f"{pc3['1-200']['k']}/{pc3['1-200']['n']} vs {pc3['201-1014']['k']}/{pc3['201-1014']['n']}",
                        effect_size=f"rate ratio {pc3['1-200']['rate'] / pc3['201-1014']['rate']:.2f}",
                        ci_95=f"1-200 {ci(*pc3['1-200']['ci95'])}; 201-1014 {ci(*pc3['201-1014']['ci95'])}",
                        status="passed (descriptive)")
    if p3:
        for h, comp in (("H1", "B2+F1 vs B2"), ("H2", "B2+F2 vs B2")):
            d = p3["primary_lr"]["deltas"][comp]
            ho = p3["holdout_lr"]["deltas"][comp]
            R[h] = dict(result_summary=f"dev dAUROC {d['delta']:+.4f}; Holm p {p3['holm'][h]:.3f}; holdout {ho['delta']:+.4f}",
                        effect_size=f"{d['delta']:+.4f}", ci_95=ci(d["ci_lo"], d["ci_hi"], 4),
                        n_compared=f"dev {p3['primary_lr']['n_pos']}/{p3['primary_lr']['n_pop']}; holdout "
                                   f"{p3['holdout_lr']['n_pos']}/{p3['holdout_lr']['n_pop']}",
                        status="killed (not supported)" if not p3["verdict"][h]["success"] else "supported")
        a = p3["primary_lr"]["deltas"]
        R["H2-S7"] = dict(result_summary=f"p=234 {a['B2+F2 vs B2']['delta']:+.4f}; 232.3 {a['B2+F2[p=232.3] vs B2']['delta']:+.4f}; "
                                         f"233 {a['B2+F2[p=233] vs B2']['delta']:+.4f}",
                          effect_size=f"max |diff| {max(abs(a['B2+F2 vs B2']['delta'] - a[k]['delta']) for k in ('B2+F2[p=232.3] vs B2', 'B2+F2[p=233] vs B2')):.4f}",
                          status="supported (prediction held: insensitive to p)")
    if h3:
        q = h3["primary"]
        R["H3"] = dict(result_summary=f"T={q['T_ramanujan']:.2f} at q={q['argmax_q']} (boot CI {q['argmax_boot_ci95'][0]:.0f}-"
                                      f"{q['argmax_boot_ci95'][1]:.0f}); null 95th pct {q['null_relabel_T_q95']:.2f}",
                       effect_size=f"p relabel {q['p_relabel']:.3f}; p block {q['p_block']:.3f}",
                       n_compared=f"{q['n_marked_triplets']} marked of {q['n_sites']} triplets",
                       status="killed (not supported); power check passed post hoc")
    if p4:
        for k, key in (("E1", "E1"), ("E2", "E2")):
            d = p4[key]
            st = "killed (features hurt)" if d["ci_hi"] < 0 else ("inconclusive" if d["ci_lo"] <= 0 else "dev positive")
            R[k] = dict(result_summary=d["label"], effect_size=f"{d['delta']:+.4f}", ci_95=ci(d["ci_lo"], d["ci_hi"], 4),
                        n_compared="dev 726/65", status=st)
        e3 = p4["E3"]
        R["E3"] = dict(result_summary=f"POS-vs-POP OR/500 res a1 {e3['POSvsPOP_OR_per500_a1']['OR']:.2f}, a2 "
                                      f"{e3['POSvsPOP_OR_per500_a2']['OR']:.2f}; a1 lethal-specific OR over helix "
                                      f"{e3['a1_lethal_OR_full_helix']['OR']:.2f}; log-loss linear "
                                      f"{e3['a1_lethal_linear_vs_regions']['logloss_linear']:.4f} vs regions "
                                      f"{e3['a1_lethal_linear_vs_regions']['logloss_regions']:.4f}",
                       ci_95=f"a1 {ci(*e3['POSvsPOP_OR_per500_a1']['ci95'], 2)}; a2 {ci(*e3['POSvsPOP_OR_per500_a2']['ci95'], 2)}; "
                             f"lethal {ci(*e3['a1_lethal_OR_full_helix']['ci95'], 2)}",
                       status="POS/POP gradient: inconclusive; lethal gradient present, linear = regions (prediction failed)")
        e4 = p4["E4"]
        hol = p4["holdout"].get("E4")
        R["E4"] = dict(result_summary=f"dev AC>=2: A/S {e4['prop_small']:.2f} vs other {e4['prop_other']:.2f} (p {e4['p_one_sided']:.4f})"
                                      + (f"; holdout {hol['prop_small']:.2f} vs {hol['prop_other']:.2f} (p {hol['p_one_sided']:.2f})" if hol else ""),
                       effect_size=f"diff {e4['diff']:+.3f}; OR {e4['OR']:.2f}", n_compared="dev POP 130; holdout POP 28",
                       status="dev positive; NOT confirmed on holdout" if hol and hol["p_one_sided"] >= 0.05 else "see report")
        e5 = p4["E5"]
        R["E5"] = dict(result_summary=f"gap CV {e5['gap_cv']:.2f} (null {e5['null_gap_cv_mean']:.2f}, p {e5['p_gap_cv']:.4f}); "
                                      f"dispersion {e5['dispersion_index_10trip']:.2f} (p {e5['p_di']:.3f})",
                       status="partly supported: clustered, not lattice (hypothesis-generating)")
        e6 = p4["E6"]
        R["E6"] = dict(result_summary="; ".join(f"{g} r {e6[g]['r_lag78']:+.2f} p {e6[g]['p_two_sided']:.2f}" for g in C.GENES),
                       status="killed (no lag-78 coherence)")
        e7 = p4["E7"]
        R["E7"] = dict(result_summary="; ".join(f"p={k}: {v['n_distinct_phases']} phases, {v['n_distinct_gaps']} gap lengths, max gap {v['max_gap']:.4f}"
                                                for k, v in e7.items()), status="supported (Proposition, exhaustive)")
        R["E8"] = dict(result_summary=f"B0+F1 {p4['E8a']['delta']:+.4f} {ci(p4['E8a']['ci_lo'], p4['E8a']['ci_hi'], 4)}; "
                                      f"B0+F2 {p4['E8b']['delta']:+.4f} {ci(p4['E8b']['ci_lo'], p4['E8b']['ci_hi'], 4)}",
                       status="killed (no gain over the best baseline)")
        R["E9"] = dict(result_summary="; ".join(f"{k} {v['delta']:+.4f} {ci(v['ci_lo'], v['ci_hi'], 4)}" for k, v in p4["E9"].items()),
                       status="supported (H1 null robust to encoding/window)")
        e10 = p4["E10"]
        R["E10"] = dict(result_summary="; ".join(f"{g} T {e10[g]['T']:.2f} q {e10[g]['argmax_q']} p {e10[g]['p_relabel']:.2f}" for g in C.GENES),
                        status="killed (no periodicity)")
    if ps:
        s = []
        for sch in ("primary", "S3_overlap_POP"):
            r = ps[sch]
            s.append(f"{sch}: p=234 {r['234']['delta']:+.4f} rank {r['rank_of_234_desc']}/{r['n_periods']}; range "
                     f"{min(r[str(p)]['delta'] for p in (100, 117, 150, 175, 200, 234, 260, 300, 350, 400, 507)):+.4f}.."
                     f"{max(r[str(p)]['delta'] for p in (100, 117, 150, 175, 200, 234, 260, 300, 350, 400, 507)):+.4f}; "
                     f"15-df spline vs B2 {r['B2_spline15_vs_B2']['delta']:+.4f}; F2 over 15-df spline "
                     f"{r['B2spline15+F2_vs_B2spline15']['delta']:+.4f} {ci(r['B2spline15+F2_vs_B2spline15']['ci_lo'], r['B2spline15+F2_vs_B2spline15']['ci_hi'], 4)}")
        R["E12"] = dict(result_summary=" | ".join(s), status="see REPORT (red team of H2)")
    cal = J("p4_calibration.json")
    if cal and p3:
        a = p3["primary_lr"]["deltas"]
        s = []
        for k, obs in (("F1", a["B2+F1 vs B2"]["delta"]), ("F2", a["B2+F2 vs B2"]["delta"])):
            c = cal[k]
            ds = [x["delta"] for x in c["draws"]]
            s.append(f"permuted {k}: mean {c['mean']:+.4f}, SD {c['sd']:.4f}, range {c['min']:+.4f}..{c['max']:+.4f}, "
                     f"{c['n_ci_excluding_0']}/{len(ds)} CIs exclude 0; observed {obs:+.4f} exceeds "
                     f"{sum(obs > d for d in ds)}/{len(ds)} draws")
        n_sig = cal["F1"]["n_ci_excluding_0"] + cal["F2"]["n_ci_excluding_0"]
        R["E13"] = dict(result_summary=" | ".join(s), n_compared="dev 726/65; 10 draws each",
                        status=f"partly supported: bootstrap CIs miscalibrated ({n_sig}/20 null copies exclude 0); "
                               "prediction that observed values fall inside the permuted range failed for H2")
    for r in rows:
        if r["id"] in R:
            for k, v in R[r["id"]].items():
                r[k] = v
    with open(LEDGER, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f"ledger updated: {len(R)} rows filled; {len(rows)} ideas logged")


if __name__ == "__main__":
    main()
