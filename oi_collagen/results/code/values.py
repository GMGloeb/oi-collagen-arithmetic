"""Every number quoted in REPORT.md and the manuscript, computed from the result tables.

compute(results_dir) -> (V, TB): V maps placeholder names to formatted strings; TB holds the manuscript tables.
"""
import importlib
import json
import os
import platform

import pandas as pd

MINUS = "\u2212"


def f(x, nd=3, sign=False):
    s = f"{x:+.{nd}f}" if sign else f"{x:.{nd}f}"
    return s.replace("-", MINUS)


def ci(lo, hi, nd=3):
    return f"{f(lo, nd, True)} to {f(hi, nd, True)}"


def pv(p):
    return f"{p:.3f}" if p < 0.01 else f"{p:.2f}"


def compute(R):
    T = os.path.join(R, "tables")
    J = lambda n: json.load(open(os.path.join(T, n)))  # noqa: E731
    p0, p1, p3, h3, p4 = J("p0_audit.json"), J("p1_controls.json"), J("p3_results.json"), J("p3_h3.json"), J("p4_explore.json")
    ps = J("p4_period_scan.json")
    cal = J("p4_calibration.json") if os.path.exists(os.path.join(T, "p4_calibration.json")) else None
    units = pd.read_csv(os.path.join(T, "units.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    u0 = units[units.triplet_phase == 0]
    V = {}
    cc = p0["class_counts_all"]
    V["N_UNITS_ALL"] = f"{p0['units_total']:,}"
    V["N_UNITS"] = f"{len(u0):,}"
    V["N_POS"] = f"{cc['POS_only']:,}"
    V["N_POP"] = f"{cc['POP_only']}"
    V["N_OVL"] = f"{cc['overlap']}"
    V["POP_A2"] = f"{p0['class_counts']['COL1A2']['POP_only']}"
    gn = u0[u0["pop"].astype(str).str.lower() == "true"]
    V["N_GN"] = f"{len(gn)}"
    V["PCT_OVL"] = f"{100 * cc['overlap'] / len(gn):.0f}"
    V["PCT_SINGLE"] = f"{100 * (gn.ac == 1).mean():.0f}"
    tsf = p0["transition_fraction_by_class"]
    V["TS_POS"], V["TS_POP"], V["TS_OVL"] = (f"{100 * tsf[k]['frac_ts']:.0f}" for k in ("POS_only", "POP_only", "overlap"))
    alt = pd.read_csv(os.path.join(T, "p0_alt_by_class.tsv"), sep="\t", index_col=0)
    V["AS_POP"] = f"{100 * (alt.loc['POP_only', 'A'] + alt.loc['POP_only', 'S']) / alt.loc['POP_only'].sum():.0f}"
    V["AS_POS"] = f"{100 * (alt.loc['POS_only', 'A'] + alt.loc['POS_only', 'S']) / alt.loc['POS_only'].sum():.0f}"
    V["CV_ROWS"] = f"{p0['brief_counts']['clinvar_raw_rows']:,}"
    V["GN_A1"] = f"{p0['brief_counts']['gnomad_variants']['COL1A1']:,}"
    V["GN_A2"] = f"{p0['brief_counts']['gnomad_variants']['COL1A2']:,}"
    sp = p0["class_counts_by_split"]
    V["DEV_POS"], V["DEV_POP"] = f"{sp['dev']['POS_only']}", f"{sp['dev']['POP_only']}"
    V["HO_POS"], V["HO_POP"] = f"{sp['holdout']['POS_only']}", f"{sp['holdout']['POP_only']}"

    pc1 = p1["PC1"]
    V["PC1_LIT"] = f"{pc1['COL1A1']['full_helix_q3_share']:.3f}"
    pc2 = p1["PC2"]
    V["PC2_R2_A1"], V["PC2_R2_A2"] = pv(pc2["COL1A1_kd"]["R2"]["p_value"]), pv(pc2["COL1A2_kd"]["R2"]["p_value"])
    V["PC2_F2_A1"], V["PC2_F2_A2"] = pv(pc2["COL1A1_kd"]["F2"]["p_value"]), pv(pc2["COL1A2_kd"]["F2"]["p_value"])
    V["PC2_CHG_MIN"] = f"{min(pc2[f'{g}_charge'][m]['p_value'] for g in ('COL1A1', 'COL1A2') for m in ('R1', 'R2', 'F1', 'F2', 'L')):.2f}"
    pc3 = p1["PC3"]["lethal_specific_plp"]
    for i, k in ((1, "1-200"), (2, "201-1014")):
        V[f"PC3_K{i}"], V[f"PC3_N{i}"] = str(pc3[k]["k"]), str(pc3[k]["n"])
        V[f"PC3_R{i}"] = f"{100 * pc3[k]['rate']:.1f}"
        V[f"PC3_CI{i}"] = f"{100 * pc3[k]['ci95'][0]:.1f} to {100 * pc3[k]['ci95'][1]:.1f}%"

    m = p3["primary_lr"]["metrics"]
    d = p3["primary_lr"]["deltas"]
    V["B0_AUC"] = f"{m['B0']['auroc']:.2f}"
    V["D_B1B0"] = f"{f(d['B1 vs B0']['delta'], 3, True)} (95% CI {ci(d['B1 vs B0']['ci_lo'], d['B1 vs B0']['ci_hi'])})"
    V["D_B2B1"] = f(d['B2 vs B1']['delta'], 3, True)
    V["D_B2B1_CI"] = ci(d["B2 vs B1"]["ci_lo"], d["B2 vs B1"]["ci_hi"])
    V["D_B3B2"] = f"{f(d['B3 vs B2']['delta'], 3, True)} ({ci(d['B3 vs B2']['ci_lo'], d['B3 vs B2']['ci_hi'])})"
    V["D_TS"] = f"{f(d['B0+ts vs B0']['delta'], 3, True)}, 95% CI {ci(d['B0+ts vs B0']['ci_lo'], d['B0+ts vs B0']['ci_hi'])}"
    fc = p3["final_model_coefficients"]
    V["C_B2"], V["C_B2F2"] = f"{fc['B2']['C']:g}", f"{fc['B2+F2']['C']:g}"
    V["SLOPE_B0"], V["SLOPE_B2"] = f"{m['B0']['cal_slope']:.2f}", f"{m['B2']['cal_slope']:.2f}"
    for h, comp in (("H1", "B2+F1 vs B2"), ("H2", "B2+F2 vs B2")):
        x = d[comp]
        V[f"{h}_D"] = f(x["delta"], 3, True)
        V[f"{h}_CI"] = ci(x["ci_lo"], x["ci_hi"])
        V[f"{h}_P"] = pv(x["p_boot"])
        V[f"{h}_HOLM"] = pv(p3["holm"][h])
        V[f"{h}_DLL"] = f"{f(x['d_logloss']['delta'], 3, True)} ({ci(x['d_logloss']['ci_lo'], x['d_logloss']['ci_hi'])})"
        ho = p3["holdout_lr"]["deltas"][comp]
        V[f"{h}_HO"] = f(ho["delta"], 3, True)
        V[f"{h}_HO_CI"] = ci(ho["ci_lo"], ho["ci_hi"])
    V["S7_2323"] = f(d["B2+F2[p=232.3] vs B2"]["delta"], 3, True)
    V["S7_233"] = f(d["B2+F2[p=233] vs B2"]["delta"], 3, True)
    s3 = p3["S3_overlap_POP"]["deltas"]["B2+F2 vs B2"]
    V["S3_H2"], V["S3_H2_CI"] = f(s3["delta"], 3, True), ci(s3["ci_lo"], s3["ci_hi"])
    e9 = [v["delta"] for v in p4["E9"].values()]
    V["E9_MIN"], V["E9_MAX"] = f(min(e9), 3, True), f(max(e9), 3, True)
    xg = p3["holdout_gbt"]["deltas"]["B2+F1 vs B2"]
    V["S5HO_H1"] = f"{f(xg['delta'], 3, True)} (95% CI {ci(xg['ci_lo'], xg['ci_hi'])})"
    V["E8A"] = f"{f(p4['E8a']['delta'], 3, True)}, 95% CI {ci(p4['E8a']['ci_lo'], p4['E8a']['ci_hi'])}"
    pr = ps["primary"]
    periods = [100, 117, 150, 175, 200, 234, 260, 300, 350, 400, 507]
    dd = [pr[str(p)]["delta"] for p in periods]
    V["SCAN_MIN"], V["SCAN_MAX"] = f(min(dd), 3, True), f(max(dd), 3, True)
    V["SCAN_RANK"], V["SCAN_N"] = str(pr["rank_of_234_desc"]), str(pr["n_periods"])
    V["SCAN_400"] = f"{f(pr['400']['delta'], 3, True)}, 95% CI {ci(pr['400']['ci_lo'], pr['400']['ci_hi'])}"
    V["SPL15"] = f"{f(pr['B2_spline15_vs_B2']['delta'], 3, True)}"
    x = pr["B2spline15+F2_vs_B2spline15"]
    V["F2_OVER_SPL15"] = f"{f(x['delta'], 3, True)} (95% CI {ci(x['ci_lo'], x['ci_hi'])})"
    if cal:
        allabs = []
        for k in ("F1", "F2"):
            ds = [y["delta"] for y in cal[k]["draws"]]
            allabs += [abs(v) for v in ds]
            V[f"CAL_{k}_MIN"], V[f"CAL_{k}_MAX"] = f(min(ds), 3, True), f(max(ds), 3, True)
            V[f"CAL_{k}_SIG"] = str(cal[k]["n_ci_excluding_0"])
            obs = d["B2+F1 vs B2" if k == "F1" else "B2+F2 vs B2"]["delta"]
            V[f"CAL_{k}_RANK"] = str(sum(obs > v for v in ds))
            V[f"CAL_{k}_MEAN"] = f(sum(ds) / len(ds), 3, True)
            V[f"CAL_{k}_P"] = f"{(1 + sum(v >= obs for v in ds)) / (1 + len(ds)):.2f}"
        V["CAL_MAXABS"] = f"{max(allabs):.3f}"
        V["CAL_SIG_TOTAL"] = str(cal["F1"]["n_ci_excluding_0"] + cal["F2"]["n_ci_excluding_0"])
    q = h3["primary"]
    V["H3_SITES"], V["H3_T"], V["H3_Q"] = str(q["n_sites"]), f"{q['T_ramanujan']:.2f}", str(q["argmax_q"])
    V["H3_BOOT"] = f"{q['argmax_boot_ci95'][0]:.0f} to {q['argmax_boot_ci95'][1]:.0f}"
    V["H3_NULL95"] = f"{q['null_relabel_T_q95']:.2f}"
    V["H3_PA"], V["H3_PB"] = f"{q['p_relabel']:.3f}", f"{q['p_block']:.3f}"
    others = [q["p_relabel_dft"], q["p_block_dft"], h3["sens_lethal_any"]["p_relabel"], h3["sens_lethal_any"]["p_block"]]
    V["H3_OTHER_MIN"] = f"{min(others):.2f}"
    ck = h3["checks"]
    V["H3_SYN39"], V["H3_SYN26"] = f"{ck['synthetic_period_39']['T']:.1f}", f"{ck['synthetic_period_26']['T']:.1f}"
    V["H3_Q1_SITES"] = str(ck["pos_sites_by_helix_quarter"][0])
    V["H3_LF"], V["H3_LF_NULL"] = f"{ck['low_frequency_share']['observed']:.3f}", f"{ck['low_frequency_share']['null_mean']:.3f}"
    V["H3_LF_P"] = pv(ck["low_frequency_share"]["p_upper"])
    e5 = p4["E5"]
    V["E5_CV"], V["E5_CV_NULL"], V["E5_P"] = f"{e5['gap_cv']:.2f}", f"{e5['null_gap_cv_mean']:.2f}", f"{e5['p_gap_cv']:.4f}"
    V["E1"] = f"{f(p4['E1']['delta'], 3, True)}, 95% CI {ci(p4['E1']['ci_lo'], p4['E1']['ci_hi'])}"
    V["E2"] = f"{f(p4['E2']['delta'], 3, True)} (95% CI {ci(p4['E2']['ci_lo'], p4['E2']['ci_hi'])})"
    e4, e4h = p4["E4"], p4["holdout"].get("E4")
    V["E4_DEV"] = f"{e4['prop_small']:.2f} against {e4['prop_other']:.2f}; one-sided p = {pv(e4['p_one_sided'])}"
    V["E4_HO"] = f"{e4h['prop_small']:.2f} against {e4h['prop_other']:.2f}; p = {pv(e4h['p_one_sided'])}" if e4h else "not tested"
    e3 = p4["E3"]
    V["E3_OR"] = f"{e3['a1_lethal_OR_full_helix']['OR']:.1f}, 95% CI {e3['a1_lethal_OR_full_helix']['ci95'][0]:.1f} to {e3['a1_lethal_OR_full_helix']['ci95'][1]:.1f}"
    V["E3_LL_LIN"] = f"{e3['a1_lethal_linear_vs_regions']['logloss_linear']:.3f}"
    V["E3_LL_REG"] = f"{e3['a1_lethal_linear_vs_regions']['logloss_regions']:.3f}"
    # software versions
    env = os.path.join(R, "environment.txt")
    vers = {}
    if os.path.exists(env):
        for line in open(env):
            parts = line.split()
            if len(parts) >= 2:
                vers[parts[0]] = parts[1]
    else:
        vers["python"] = platform.python_version()
        for pk in ("numpy", "scipy", "pandas", "sklearn", "statsmodels", "matplotlib"):
            vers[pk] = importlib.import_module(pk).__version__
    V["PY"], V["NUMPY"], V["SCIPY"], V["PANDAS"] = vers["python"], vers["numpy"], vers["scipy"], vers["pandas"]
    V["SKLEARN"], V["STATSMODELS"], V["MPL"] = vers["sklearn"], vers["statsmodels"], vers["matplotlib"]

    # ---------------- tables ----------------
    TB = {}
    der = os.path.join(os.path.dirname(R), "derived")
    cv = pd.read_csv(os.path.join(der, "clinvar_gly_substitutions_COL1A1_COL1A2.tsv"), sep="\t", dtype=str, keep_default_na=False)
    gnd = pd.read_csv(os.path.join(der, "gnomad_v4_gly_substitutions_COL1A1_COL1A2.tsv"), sep="\t", dtype=str, keep_default_na=False)
    G = ("COL1A1", "COL1A2")
    def trio(fn):
        a = [fn(g) for g in G]
        return [f"{a[0]:,}", f"{a[1]:,}", f"{a[0] + a[1]:,}"]
    cc_g = p0["class_counts"]
    u0h = u0.assign(ho=u0.holdout.astype(str).str.lower() == "true")
    pos_any = u0h.pos_any.astype(str).str.lower() == "true"
    ls = u0h.lethal_specific_plp.astype(str).str.lower() == "true"
    TB["t1"] = [
        ["ClinVar SNVs at glycine codons (GRCh38)"] + trio(lambda g: int((cv.gene == g).sum())),
        ["  of which missense in the triple helix"] + trio(lambda g: int(((cv.gene == g) & (cv.variant_class == "missense") & (cv.in_triple_helix == "1")).sum())),
        ["gnomAD v4 missense SNVs at helix glycine codons"] + trio(lambda g: int(((gnd.gene == g) & (gnd.variant_class == "missense") & (gnd.in_triple_helix == "1")).sum())),
        ["Substitution units, Gly-X-Y glycines"] + trio(lambda g: int((u0.gene == g).sum())),
        ["  POS-only (ClinVar P/LP, not in gnomAD)"] + trio(lambda g: cc_g[g]["POS_only"]),
        ["  POP-only (gnomAD, not P/LP)"] + trio(lambda g: cc_g[g]["POP_only"]),
        ["  Both (overlap)"] + trio(lambda g: cc_g[g]["overlap"]),
        ["  VUS or conflicting only"] + trio(lambda g: cc_g[g]["VUS_conflict"]),
        ["  Other ClinVar classes only"] + trio(lambda g: cc_g[g]["other"]),
        ["Development set, POS-only / POP-only"] + [f"{int(((u0h.gene == g) & ~u0h.ho & (u0h.cls == 'POS_only')).sum())} / {int(((u0h.gene == g) & ~u0h.ho & (u0h.cls == 'POP_only')).sum())}" for g in G] + [f"{sp['dev']['POS_only']} / {sp['dev']['POP_only']}"],
        ["Holdout set, POS-only / POP-only"] + [f"{int(((u0h.gene == g) & u0h.ho & (u0h.cls == 'POS_only')).sum())} / {int(((u0h.gene == g) & u0h.ho & (u0h.cls == 'POP_only')).sum())}" for g in G] + [f"{sp['holdout']['POS_only']} / {sp['holdout']['POP_only']}"],
        ["POS units with a lethal-specific tag"] + trio(lambda g: int(((u0h.gene == g) & pos_any & ls).sum())),
        ["Excluded: glycines at X or Y positions"] + trio(lambda g: cc_g[g]["XY_gly"]),
    ]
    names = {"B0": "B0: chain + substituting residue", "B1": "B1: B0 + position spline + distance to end",
             "B2": "B2: B1 + local X/Y proline and charge", "B3": "B3: B2 + 2007 α1(I) regions",
             "B2+F1": "B2 + F1 (Ramanujan shares)", "B2+F2": "B2 + F2 (D-phase, p = 234)"}
    hoA = p3["holdout_lr"]["auroc"]
    TB["t2"] = [[names[k], f(m[k]["auroc"]), f(m[k]["auprc_pop"]), f(m[k]["logloss"]), f(m[k]["brier"]), f(m[k]["cal_slope"], 2), f(hoA[k])]
                for k in ("B0", "B1", "B2", "B3", "B2+F1", "B2+F2")]
    def dci(x):
        return f"{f(x['delta'], 3, True)} ({ci(x['ci_lo'], x['ci_hi'])})"
    rows3 = [("Primary analysis (development CV)", "primary_lr", "B2+F1 vs B2", "B2+F2 vs B2"),
             ("Holdout, single evaluation", "holdout_lr", "B2+F1 vs B2", "B2+F2 vs B2"),
             ("S1: POS with assertion criteria", "S1_crit", "B2+F1 vs B2", "B2+F2 vs B2"),
             ("S2: overlap counted as POS", "S2_overlap_POS", "B2+F1 vs B2", "B2+F2 vs B2"),
             ("S3: overlap counted as POP", "S3_overlap_POP", "B2+F1 vs B2", "B2+F2 vs B2"),
             ("S4: POP with allele count ≥ 2", "S4_ac2", "B2+F1 vs B2", "B2+F2 vs B2"),
             ("S5: gradient-boosted trees", "S5_gbt", "B2+F1 vs B2", "B2+F2 vs B2"),
             ("S5: boosted trees, holdout", "holdout_gbt", "B2+F1 vs B2", "B2+F2 vs B2"),
             ("S6: B3 as base model", "primary_lr", "B3+F1 vs B3", "B3+F2 vs B3")]
    TB["t3"] = []
    for lab, key, c1, c2 in rows3:
        blk = p3[key]
        TB["t3"].append([lab, f"{blk['n_pos']} / {blk['n_pop']}", dci(blk["deltas"][c1]), dci(blk["deltas"][c2])])
    TB["t3"].append(["S7: D-period 232.3 / 233 residues", f"{p3['primary_lr']['n_pos']} / {p3['primary_lr']['n_pop']}", "",
                     f"{f(d['B2+F2[p=232.3] vs B2']['delta'], 3, True)} / {f(d['B2+F2[p=233] vs B2']['delta'], 3, True)}"])
    e10 = p4["E10"]
    e6 = p4["E6"]
    TB["t4"] = [
        ["Coding theory", "X/Y entropy and proline density added to B2", "small gain", f"ΔAUROC {V['E1']}", "Not supported"],
        ["Mechanobiology", "Distance to UniProt functional sites added to B2", "small gain", f"ΔAUROC {V['E2']}", "Inconclusive"],
        ["Polymer folding", "C-to-N gradient vs 2007 regions (α1(I) lethal tags)", "regions fit better", f"OR {V['E3_OR']}; log-loss {V['E3_LL_LIN']} vs {V['E3_LL_REG']}", "Not supported"],
        ["Population genetics", "Ala/Ser carriers more often at AC ≥ 2", "difference ≥ 0.10", f"development {V['E4_DEV']}; holdout {V['E4_HO']}", "Not confirmed"],
        ["Spatial statistics", "Clustering of α2(I) lethal tags", "clustered, not regular", f"gap CV {V['E5_CV']} vs {V['E5_CV_NULL']} (p = {V['E5_P']})", "Supported"],
        ["Crystallography", "Correlation of log-odds one D-period apart", "|r| < 0.2", f"r = {f(e6['COL1A1']['r_lag78'], 2, True)} (p = {e6['COL1A1']['p_two_sided']:.2f}), {f(e6['COL1A2']['r_lag78'], 2, True)} (p = {e6['COL1A2']['p_two_sided']:.2f})", "No coherence"],
        ["Signal processing", "Periodicity of POP-only positions", "none", f"p = {e10['COL1A1']['p_relabel']:.2f} (α1), {e10['COL1A2']['p_relabel']:.2f} (α2)", "None found"],
        ["Number theory", "F1 with other encodings and windows", "|Δ| < 0.02", f"ΔAUROC {V['E9_MIN']} to {V['E9_MAX']}", "Supported"],
        ["Added check", "Sinusoids of 11 periods (100 to 507)", "234 not special", f"range {V['SCAN_MIN']} to {V['SCAN_MAX']}; 234 ranked {V['SCAN_RANK']} of {V['SCAN_N']}", "Supported"],
    ]
    if cal:
        TB["t4"].append(["Added check", "Permuted F1 and F2 (10 copies each)", "spread ≥ 0.015",
                         f"F1 {V['CAL_F1_MIN']} to {V['CAL_F1_MAX']}; F2 {V['CAL_F2_MIN']} to {V['CAL_F2_MAX']}; {V['CAL_SIG_TOTAL']} of 20 intervals exclude 0; real F2 above all 10 copies", "Partly supported"])

    # ---- red-team outputs (independent re-analysis), if present ----
    RTD = os.path.join(R, "red_team")
    if os.path.exists(os.path.join(RTD, "rt04_refit.json")):
        rt4 = json.load(open(os.path.join(RTD, "rt04_refit.json")))
        rt4b = json.load(open(os.path.join(RTD, "rt04b_fixedC_baselines.json")))
        rt5 = json.load(open(os.path.join(RTD, "rt05_perm_null.json")))
        rt6 = json.load(open(os.path.join(RTD, "rt06_holdout_diag.json")))
        rt8 = json.load(open(os.path.join(RTD, "rt08_adjacency.json")))
        V["RT_NULL_K"] = str(rt5["F1"]["n_ci_excluding_0"] + rt5["F2"]["n_ci_excluding_0"])
        V["RT_NULL_N"] = str(rt5["F1"]["n_draws"] + rt5["F2"]["n_draws"])
        V["RT_B2_C001"] = f"{rt4b['auroc']['B2@C=0.01']:.3f}"
        V["RT_B2_C100"] = f"{rt4b['auroc']['B2@C=100']:.3f}"
        fixed = [rt4b["deltas"][f"B2 vs B1 @C={c}"] for c in ("0.01", "0.1", "1", "100")]
        V["RT_B2B1_MIN"] = f(min(x["delta"] for x in fixed), 3, True)
        V["RT_B2B1_MAX"] = f(max(x["delta"] for x in fixed), 3, True)
        V["RT_HO_SAMEC"] = f(rt6["delta_H2_same_C_0.1"], 3, True)
        V["RT_CCHG_F2"] = f"{100 * rt4['frac_folds_C_changed_B2+F2']:.0f}"
        x = rt4["deltas"]["B2+F2@C(B2) vs B2"]
        V["RT_H2_ATCB2"] = f"{f(x['delta'], 3, True)} (95% CI {ci(x['ci_lo'], x['ci_hi'])})"
        x = rt4["deltas"]["B2+F2@C=100 vs B2@C=100"]
        V["RT_H2_WEAK"] = f"{f(x['delta'], 3, True)} (95% CI {ci(x['ci_lo'], x['ci_hi'])})"
        V["RT_H2_WEAK_HI"] = f"{x['ci_hi']:.2f}"
        V["RT_ADJ"] = f"{100 * sum(r['frac_test_within_1_triplet_of_train'] for r in rt8['cv']) / len(rt8['cv']):.0f}"

    return V, TB
