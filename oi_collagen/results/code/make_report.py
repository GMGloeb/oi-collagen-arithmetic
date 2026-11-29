"""Generate results/REPORT.md from the result tables, the red-team outputs and the verification record.

Every number in the report is filled from a file; none is typed by hand. Usage: python3 make_report.py
"""
from __future__ import annotations

import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import values  # noqa: E402
from values import ci, f, pv  # noqa: E402

R = C.RESULTS
T = C.TABLES
RT = os.path.join(R, "red_team")


def J(p):
    return json.load(open(p))


V, TB = values.compute(R)
p0, p1, p3, h3, p4 = (J(os.path.join(T, n)) for n in ("p0_audit.json", "p1_controls.json", "p3_results.json",
                                                      "p3_h3.json", "p4_explore.json"))
ps, cal = J(os.path.join(T, "p4_period_scan.json")), J(os.path.join(T, "p4_calibration.json"))
E = dict(V)

# ---- positive controls ----
pc1 = p1["PC1"]
E["PC1_LAT"] = f"{min(pc1[g]['lattice_full_q3_share'] for g in C.GENES):.6f}"
E["PC1_FFT"] = f"{max(pc1[g]['max_abs_diff_ramanujan_vs_fft_windows'] for g in C.GENES):.0e}"
E["PC1_PROP"] = f"{pc1['dft_equivalence_max_abs_err']:.0e}"
E["PC1_WMIN"] = f"{min(min(pc1[g]['min_window_q3_share'].values()) for g in C.GENES):.3f}"
pc2 = p1["PC2"]
for g, a in (("COL1A1", "A1"), ("COL1A2", "A2")):
    for enc, e in (("kd", "KD"), ("charge", "CH")):
        for m in ("R1", "R2", "F1", "F2", "L"):
            E[f"PC2_{a}_{e}_{m}"] = pv(pc2[f"{g}_{enc}"][m]["p_value"])
            E[f"PC2_{a}_{e}_{m}_ARG"] = str(pc2[f"{g}_{enc}"][m]["argmax_p"])
rs = pc2["resolvability"]
E["RES_SPAN"] = f"{rs['ratio_bin_to_spacing']:.1f}"
E["RES_ADJ"] = f"{(1 / 1014) / (1 / 233 - 1 / 234):.0f}"
E["RES_COS"] = f"{rs['principal_cos_max_S234_S233']:.4f}"

# ---- baselines / sensitivity ----
m = p3["primary_lr"]["metrics"]
d = p3["primary_lr"]["deltas"]
E["POP_PREV"] = f"{int(V['DEV_POP']) / (int(V['DEV_POP']) + int(V['DEV_POS'])):.3f}"
fc = p3["final_model_coefficients"]
E["C_B0"], E["C_B1"] = f"{fc['B0']['C']:g}", f"{fc['B1']['C']:g}"


def dline(x):
    return f"{f(x['delta'], 3, True)} ({ci(x['ci_lo'], x['ci_hi'])})"


for k, comp in (("H1", "B2+F1 vs B2"), ("H2", "B2+F2 vs B2")):
    E[f"{k}_DAUPRC"] = dline(d[comp]["d_auprc_pop"])
sens_rows = []
for lab, key in (("S1 POS with assertion criteria", "S1_crit"), ("S2 overlap → POS", "S2_overlap_POS"),
                 ("S3 overlap → POP", "S3_overlap_POP"), ("S4 POP with AC ≥ 2", "S4_ac2"),
                 ("S5 boosted trees (dev)", "S5_gbt")):
    b = p3[key]
    h1, h2 = b["deltas"]["B2+F1 vs B2"], b["deltas"]["B2+F2 vs B2"]
    sens_rows.append(f"| {lab} | {b['n_pos']} / {b['n_pop']} | {dline(h1)} | {dline(h2)} | "
                     f"{dline(h1['d_auprc_pop'])} | {dline(h2['d_auprc_pop'])} |")
b = p3["holdout_gbt"]
sens_rows.append(f"| S5 boosted trees (holdout) | {b['n_pos']} / {b['n_pop']} | {dline(b['deltas']['B2+F1 vs B2'])} | "
                 f"{dline(b['deltas']['B2+F2 vs B2'])} | — | — |")
sens_rows.append(f"| S6 base B3 instead of B2 | {p3['primary_lr']['n_pos']} / {p3['primary_lr']['n_pop']} | "
                 f"{dline(d['B3+F1 vs B3'])} | {dline(d['B3+F2 vs B3'])} | {dline(d['B3+F1 vs B3']['d_auprc_pop'])} | "
                 f"{dline(d['B3+F2 vs B3']['d_auprc_pop'])} |")
sens_rows.append(f"| S7 D-period 232.3 / 233 (H2 only) | {p3['primary_lr']['n_pos']} / {p3['primary_lr']['n_pop']} | — | "
                 f"{dline(d['B2+F2[p=232.3] vs B2'])} / {dline(d['B2+F2[p=233] vs B2'])} | — | — |")
sens_rows.append(f"| S8 B0 + transition vs B0 | {p3['primary_lr']['n_pos']} / {p3['primary_lr']['n_pop']} | "
                 f"{dline(d['B0+ts vs B0'])} (B0 + ts vs B0) | — | — | — |")
E["SENS_ROWS"] = "\n".join(sens_rows)
excl = []
for key, lab in (("S1_crit", "S1"), ("S2_overlap_POS", "S2"), ("S3_overlap_POP", "S3"), ("S4_ac2", "S4"), ("S5_gbt", "S5"),
                 ("holdout_gbt", "S5 holdout"), ("holdout_lr", "holdout")):
    for comp, h in (("B2+F1 vs B2", "H1"), ("B2+F2 vs B2", "H2")):
        x = p3[key]["deltas"][comp]
        if x["ci_lo"] > 0 or x["ci_hi"] < 0:
            excl.append(f"{lab} {h} ({dline(x)})")
x = d["B0+ts vs B0"]
if x["ci_lo"] > 0 or x["ci_hi"] < 0:
    excl.append(f"S8 ({dline(x)})")
E["EXCL_LIST"] = "; ".join(excl)

# ---- H3 ----
rows = []
for key, lab in (("primary", "lethal-specific, P/LP rows (primary)"), ("sens_lethal_any", "lethal-any, P/LP rows"),
                 ("sens_allsig", "lethal-specific, any significance")):
    q = h3[key]
    rows.append(f"| {lab} | {q['n_marked_triplets']} / {q['n_sites']} | {q['T_ramanujan']:.2f} ({q['argmax_q']}) | "
                f"{q['p_relabel']:.3f} | {q['p_block']:.3f} | {q['T_dft']:.2f} ({q['argmax_q_dft']}), "
                f"{q['p_relabel_dft']:.2f} / {q['p_block_dft']:.2f} |")
E["H3_ROWS"] = "\n".join(rows)
E["H3_RATIO78"] = f"{h3['primary']['ratio_to_78']:.2f}"
ck = h3["checks"]
E["H3_QUART"] = "/".join(str(x) for x in ck["marks_by_helix_quarter"])
E["H3_SQUART"] = "/".join(str(x) for x in ck["pos_sites_by_helix_quarter"])

# ---- exploratory ----
e3 = p4["E3"]
E["E3_A1"] = f"{e3['POSvsPOP_OR_per500_a1']['OR']:.2f} ({e3['POSvsPOP_OR_per500_a1']['ci95'][0]:.2f}–{e3['POSvsPOP_OR_per500_a1']['ci95'][1]:.2f})"
E["E3_A2"] = f"{e3['POSvsPOP_OR_per500_a2']['OR']:.2f} ({e3['POSvsPOP_OR_per500_a2']['ci95'][0]:.2f}–{e3['POSvsPOP_OR_per500_a2']['ci95'][1]:.2f})"
E["E3_LLDIFF"] = f"{e3['a1_lethal_linear_vs_regions']['logloss_linear']:.4f} vs {e3['a1_lethal_linear_vs_regions']['logloss_regions']:.4f}"
e5, e6, e7, e10 = p4["E5"], p4["E6"], p4["E7"], p4["E10"]
E["E5_DI"] = f"{e5['dispersion_index_10trip']:.2f} (p = {e5['p_di']:.2f})"
E["E6"] = f"r = {f(e6['COL1A1']['r_lag78'], 2, True)} (α1, p = {e6['COL1A1']['p_two_sided']:.2f}), {f(e6['COL1A2']['r_lag78'], 2, True)} (α2, p = {e6['COL1A2']['p_two_sided']:.2f})"
E["E7"] = (f"p = 234: {e7['234']['n_distinct_phases']} distinct phases, spacing 1/78; p = 233: {e7['233']['n_distinct_phases']} "
           f"distinct phases, spacing 1/233; p = 232.3: {e7['232.3']['n_distinct_phases']} distinct phases with "
           f"{e7['232.3']['n_distinct_gaps']} gap lengths, largest {e7['232.3']['max_gap']:.4f}")
E["E8B"] = f"{f(p4['E8b']['delta'], 3, True)} ({ci(p4['E8b']['ci_lo'], p4['E8b']['ci_hi'])})"
E["E9_LIST"] = "; ".join(f"{k.replace('_', ', ')} {f(v['delta'], 3, True)}" for k, v in p4["E9"].items())
E["E10"] = f"α1 p = {e10['COL1A1']['p_relabel']:.2f}, α2 p = {e10['COL1A2']['p_relabel']:.2f}"
pr, s3 = ps["primary"], ps["S3_overlap_POP"]
E["SCAN_150"], E["SCAN_200"], E["SCAN_300"], E["SCAN_507"] = (dline(pr[str(p)]) for p in (150, 200, 300, 507))
E["SCAN_S3_RANK"] = str(s3["rank_of_234_desc"])
E["SCAN_S3_400"] = dline(s3["400"])
E["SPL15_S3"] = dline(s3["B2spline15+F2_vs_B2spline15"])
E["CAL_F1_SD"], E["CAL_F2_SD"] = f"{cal['F1']['sd']:.3f}", f"{cal['F2']['sd']:.3f}"

# ---- red team ----
rt4, rt4b, rt5, rt6, rt8 = (J(os.path.join(RT, n)) for n in ("rt04_refit.json", "rt04b_fixedC_baselines.json",
                                                             "rt05_perm_null.json", "rt06_holdout_diag.json",
                                                             "rt08_adjacency.json"))
E["RT_NULL"] = f"{rt5['F1']['n_ci_excluding_0'] + rt5['F2']['n_ci_excluding_0']} of {rt5['F1']['n_draws'] + rt5['F2']['n_draws']}"
E["RT_B2_C"] = ", ".join(f"{rt4b['auroc'][f'B2@C={c}']:.3f} at C = {c}" for c in ("0.01", "0.1", "1", "100"))
fixed = [rt4b["deltas"][f"B2 vs B1 @C={c}"] for c in ("0.01", "0.1", "1", "100")]
E["RT_B2B1_RANGE"] = f"{f(min(x['delta'] for x in fixed), 3, True)} to {f(max(x['delta'] for x in fixed), 3, True)}"
E["RT_B2B1_ALL_INCLUDE0"] = "every interval includes 0" if all(x["ci_lo"] <= 0 <= x["ci_hi"] for x in fixed) else "not all intervals include 0"
E["RT_H2_WEAK"] = dline(rt4["deltas"]["B2+F2@C=100 vs B2@C=100"])
E["RT_H2_ATCB2"] = dline(rt4["deltas"]["B2+F2@C(B2) vs B2"])
E["RT_H1_ATCB2"] = dline(rt4["deltas"]["B2+F1@C(B2) vs B2"])
E["RT_H1_REFIT"], E["RT_H2_REFIT"] = dline(rt4["deltas"]["B2+F1 vs B2"]), dline(rt4["deltas"]["B2+F2 vs B2"])
E["RT_CCHG_F2"] = f"{100 * rt4['frac_folds_C_changed_B2+F2']:.0f}"
E["RT_CCHG_F1"] = f"{100 * rt4['frac_folds_C_changed_B2+F1']:.0f}"
E["RT_HO_SAMEC"] = f(rt6["delta_H2_same_C_0.1"], 3, True)
E["RT_HO_OWN"] = f(rt6["delta_H2_own_innerCV"], 3, True)
E["RT_ADJ"] = f"{100 * sum(r['frac_test_within_1_triplet_of_train'] for r in rt8['cv']) / len(rt8['cv']):.0f}"
E["RT_ADJ_HO"] = f"{100 * rt8['holdout_frac_within_1_triplet_of_dev']:.0f}"

# ---- verification record ----
vr = os.path.join(R, "verification", "rebuild_check.json")
if os.path.exists(vr):
    v = J(vr)
    E["REBUILD"] = (f"A clean rebuild ran `run_all.py` from the raw files in a fresh directory ({v['runtime_min']:.0f} minutes on "
                    f"2 CPU cores, finished {v['finished_utc']}). Of {v['n_compared']} output tables, {v['n_identical']} were "
                    f"byte-identical to the working run and {v['n_equal_values']} more were equal in every value "
                    f"(differences: {v['n_different']}). Details: `verification/rebuild_check.json`.")
    E["RUNTIME"] = f"{v['runtime_min']:.0f}"
else:
    E["REBUILD"] = "PENDING"
    E["RUNTIME"] = "PENDING"
ledger_rows = list(__import__("csv").DictReader(open(os.path.join(R, "idea_ledger.csv"), encoding="utf-8")))
E["N_LEDGER"] = str(len(ledger_rows))
E["N_EXPL"] = str(sum(r["id"].startswith("E") for r in ledger_rows))

E["T1_ROWS"] = "\n".join("| " + " | ".join(r) + " |" for r in TB["t1"])
E["T2_ROWS"] = "\n".join("| " + " | ".join(r) + " |" for r in TB["t2"])
tpl = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "report_template.md"), encoding="utf-8").read()


def sub(mo):
    k = mo.group(1)
    if k not in E:
        raise KeyError(k)
    return E[k]


out = re.sub(r"\{\{([A-Z0-9_]+)\}\}", sub, tpl)
open(os.path.join(R, "REPORT.md"), "w", encoding="utf-8").write(out)
print(f"REPORT.md written ({len(out.split())} words); placeholders left: {re.findall(r'PENDING', out)}")
