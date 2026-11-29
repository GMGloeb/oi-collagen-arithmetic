"""Figures for REPORT.md (static PNG, matplotlib). Palette: reference categorical slots 1-3 (validated all-pairs);
neutral greys for nulls/reference marks. Reads only tables written by the analysis scripts."""
from __future__ import annotations

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, NULLC = "#191919", "#666666", "#e6e6e6", "#9c9c9c"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})


def load(name):
    with open(os.path.join(C.TABLES, name)) as f:
        return json.load(f)


def fig_controls():
    p1 = load("p1_controls.json")
    scan = load("p1_pc2_scan.json")
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
    qs = np.arange(1, 25)
    w = 0.38
    for i, (g, col) in enumerate((("COL1A1", BLUE), ("COL1A2", ORANGE))):
        sp = p1["PC1"][g]["full_spectrum"]
        ax[0].bar(qs + (i - 0.5) * w, [sp[str(q)] for q in qs], width=w, color=col, label=f"α{g[-1]}(I)")
    ax[0].set_yscale("log")
    ax[0].set_ylim(1e-6, 2)
    ax[0].set_xlabel("Ramanujan period q (residues)")
    ax[0].set_ylabel("share of non-DC energy (log)")
    ax[0].set_title("PC1  glycine indicator, full helix", loc="left", color=INK)
    ax[0].legend()
    for k, enc in ((1, "kd"), (2, "charge")):
        for g, col in (("COL1A1", BLUE), ("COL1A2", ORANGE)):
            s = scan[f"{g}_{enc}"]
            ps = sorted(int(p) for p in s)
            ax[k].plot(ps, [s[str(p)]["R1"] for p in ps], color=col, lw=1.4, label=f"α{g[-1]}(I)  S_p energy")
            q95 = p1["PC2"][f"{g}_{enc}"]["R1"]["null_q95"]
            ax[k].hlines(q95, 230, 236, color=col, lw=2.2, linestyles=":")
        ax[k].axvspan(230, 236, color=GRID, zorder=0)
        ax[k].axhline(1, color=NULLC, lw=0.8, ls="--")
        ax[k].set_xlabel("candidate D period p (residues)")
        ax[k].set_ylabel("normalised energy in S_p")
        ttl = "hydrophobicity (Kyte–Doolittle)" if enc == "kd" else "charge"
        ax[k].set_title(f"PC2  {ttl}", loc="left", color=INK)
    ax[1].legend(fontsize=8)
    fig.savefig(os.path.join(C.FIGURES, "fig1_positive_controls.png"))
    plt.close(fig)


def fig_forest():
    d = pd.read_csv(os.path.join(C.TABLES, "p3_deltas.tsv"), sep="\t")
    order = [
        ("primary_lr", "B2+F1 vs B2", "H1  B2+F1 vs B2 (dev CV)"),
        ("holdout_lr", "B2+F1 vs B2", "H1  holdout (13 POP)"),
        ("S1_crit", "B2+F1 vs B2", "H1  S1 criteria-provided POS"),
        ("S2_overlap_POS", "B2+F1 vs B2", "H1  S2 overlap → POS"),
        ("S3_overlap_POP", "B2+F1 vs B2", "H1  S3 overlap → POP"),
        ("S4_ac2", "B2+F1 vs B2", "H1  S4 POP AC ≥ 2"),
        ("S5_gbt", "B2+F1 vs B2", "H1  S5 boosted trees"),
        ("primary_lr", "B3+F1 vs B3", "H1  S6 base B3"),
        ("primary_lr", "B2+F2 vs B2", "H2  B2+F2 vs B2 (dev CV)"),
        ("holdout_lr", "B2+F2 vs B2", "H2  holdout (13 POP)"),
        ("S1_crit", "B2+F2 vs B2", "H2  S1 criteria-provided POS"),
        ("S2_overlap_POS", "B2+F2 vs B2", "H2  S2 overlap → POS"),
        ("S3_overlap_POP", "B2+F2 vs B2", "H2  S3 overlap → POP"),
        ("S4_ac2", "B2+F2 vs B2", "H2  S4 POP AC ≥ 2"),
        ("S5_gbt", "B2+F2 vs B2", "H2  S5 boosted trees"),
        ("primary_lr", "B3+F2 vs B3", "H2  S6 base B3"),
        ("primary_lr", "B2+F2[p=232.3] vs B2", "H2  S7 p = 232.3"),
        ("primary_lr", "B2+F2[p=233] vs B2", "H2  S7 p = 233"),
        ("primary_lr", "B3 vs B2", "ref  B3 vs B2 (2007 regions)"),
        ("primary_lr", "B2 vs B1", "ref  B2 vs B1 (local context)"),
        ("primary_lr", "B1 vs B0", "ref  B1 vs B0 (position)"),
        ("primary_lr", "B0+ts vs B0", "ref  S8 B0+transition vs B0"),
    ]
    rows = []
    for a, c, lab in order:
        r = d[(d.analysis == a) & (d.comparison == c)]
        if len(r):
            r = r.iloc[0]
            rows.append((lab, r.delta_auroc, r.ci_lo, r.ci_hi, a))
    fig, ax = plt.subplots(figsize=(6.4, 0.28 * len(rows) + 0.8))
    for i, (lab, m, lo, hi, a) in enumerate(rows[::-1]):
        primary = lab.endswith("(dev CV)")
        col = BLUE if primary else (ORANGE if a.startswith("holdout") else INK2)
        ax.plot([lo, hi], [i, i], color=col, lw=1.6 if primary else 1.0, solid_capstyle="round")
        ax.plot(m, i, "o", color=col, ms=6 if primary else 4.5, mec="white", mew=1)
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows[::-1]], fontsize=8)
    ax.set_xlabel("ΔAUROC (95% block-bootstrap CI)")
    ax.grid(axis="y", visible=False)
    ax.set_title("H1 / H2: added discrimination over the baseline", loc="left", color=INK)
    fig.text(0.01, -0.02, "blue = confirmatory dev estimate; orange = single holdout evaluation; grey = sensitivity / "
             "reference", fontsize=7.5, color=INK2)
    fig.savefig(os.path.join(C.FIGURES, "fig2_forest_delta_auroc.png"))
    plt.close(fig)


def fig_h3():
    h = load("p3_h3.json")["primary"]
    qs = sorted(int(q) for q in h["spectrum"])
    fig, ax = plt.subplots(figsize=(7, 3.2))
    ax.plot(qs, [h["spectrum"][str(q)] for q in qs], color=BLUE, lw=1.6, label="observed (α2 lethal-specific)")
    ax.plot(qs, [h["null_relabel_q95_pointwise"][str(q)] for q in qs], color=NULLC, lw=1.0, ls="--",
            label="random relabelling, pointwise 95th pct")
    ax.plot(qs, [h["null_block_q95_pointwise"][str(q)] for q in qs], color=INK2, lw=1.0, ls=":",
            label="circular block shuffle, pointwise 95th pct")
    ax.axhline(h["null_relabel_T_q95"], color=NULLC, lw=1.0, ls="-.", label="95th pct of the max (relabelling)")
    for k in (1, 2, 3):
        ax.axvline(78 / k, color=GRID, lw=3, zorder=0)
        ax.text(78 / k, ax.get_ylim()[1] if False else 0.02, f"78/{k}", color=INK2, fontsize=7, ha="center",
                transform=ax.get_xaxis_transform())
    ax.set_xlabel("period q (triplets)")
    ax.set_ylabel("normalised Ramanujan energy")
    ax.set_title(f"H3  α2(I) lethal-tag period spectrum  (max {h['T_ramanujan']:.2f} at q = {h['argmax_q']}; "
                 f"p = {h['p_relabel']:.3f} / {h['p_block']:.3f})", loc="left", color=INK, fontsize=9)
    ax.legend(fontsize=7.5, loc="upper right")
    fig.savefig(os.path.join(C.FIGURES, "fig3_h3_alpha2_spectrum.png"))
    plt.close(fig)


def fig_map():
    sf = pd.read_csv(os.path.join(C.TABLES, "site_features.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    sf["lethal_specific_plp"] = sf.lethal_specific_plp.astype(str).str.lower() == "true"
    fig, axes = plt.subplots(2, 1, figsize=(11, 4.6), sharex=True)
    hb = C.holdout_blocks()
    lanes = [("POS_only", "ClinVar P/LP only", BLUE, 3), ("overlap", "both", AQUA, 2), ("POP_only", "gnomAD only", ORANGE, 1)]
    for ax, g in zip(axes, C.GENES):
        x = sf[sf.gene == g]
        for b in hb[g]:
            ax.axvspan(b * 30 + 1, min(b * 30 + 30, 1014), color="#f3f3f3", zorder=0, lw=0)
        if g == "COL1A1":
            for lo, hi in ((1, 200), (691, 823), (910, 964)):
                ax.add_patch(plt.Rectangle((lo, 4.35), hi - lo, 0.3, color=INK2, alpha=0.5, lw=0))
            ax.text(1, 4.8, "2007 regions: 1–200 nonlethal; 691–823, 910–964 lethal", fontsize=7, color=INK2)
        for cls, lab, col, yv in lanes:
            hp = x[x.cls == cls].helix_pos
            ax.vlines(hp, yv - 0.35, yv + 0.35, color=col, lw=0.8, label=lab)
        le = x[x.lethal_specific_plp & (x.cls.isin(["POS_only", "overlap"]))].helix_pos.unique()
        ax.plot(le, np.full(len(le), 3.95), "v", color=INK, ms=3, label="lethal-specific tag")
        for k in range(1, 5):
            ax.axvline(1 + 234 * k, color=INK2, lw=0.6, ls=":")
        phi = ((np.arange(1, 1015) - 1) % 234) / 234
        ax.plot(np.arange(1, 1015), 0.2 + 0.2 * np.sin(2 * np.pi * phi), color=NULLC, lw=0.8)
        ax.set_yticks([0.2, 1, 2, 3, 3.95])
        ax.set_yticklabels(["D-phase sin", "gnomAD only", "both", "P/LP only", "lethal tag"], fontsize=7.5)
        ax.set_ylim(-0.1, 5.1)
        ax.grid(axis="y", visible=False)
        ax.set_title(f"α{g[-1]}(I)  ({g})", loc="left", color=INK)
    axes[1].set_xlabel("helix position (residue; Gly-X-Y numbering, 1 = first helical Gly)")
    axes[1].set_xlim(0, 1015)
    fig.text(0.01, -0.03, "light grey columns = holdout blocks; dotted verticals = multiples of 234 residues (D); "
             "grey wave = sin(2π·D-phase), the H2 feature.", fontsize=7.5, color=INK2)
    fig.tight_layout()
    fig.savefig(os.path.join(C.FIGURES, "fig4_helix_map.png"))
    plt.close(fig)


def fig_calibration():
    """Figure 5: (A) ΔAUROC for sinusoidal position features of arbitrary period (E12);
    (B) ΔAUROC from permuted, label-uninformative copies of F1 and F2 (E13) with the observed H1/H2 values."""
    ps = load("p4_period_scan.json")["primary"]
    cal = load("p4_calibration.json")
    p3 = load("p3_results.json")["primary_lr"]["deltas"]
    periods = [100, 117, 150, 175, 200, 234, 260, 300, 350, 400, 507]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4), gridspec_kw={"width_ratios": [1.6, 1]})
    for i, p in enumerate(periods):
        r = ps[str(p)]
        col = BLUE if p == 234 else INK2
        ax[0].plot([i, i], [r["ci_lo"], r["ci_hi"]], color=col, lw=1.6 if p == 234 else 1.0)
        ax[0].plot(i, r["delta"], "o", color=col, ms=6 if p == 234 else 4.5, mec="white", mew=1)
    ax[0].axhline(0, color=INK, lw=0.8)
    ax[0].set_xticks(range(len(periods)))
    ax[0].set_xticklabels([str(p) for p in periods])
    ax[0].set_xlabel("period of the added sin/cos position feature (residues)")
    ax[0].set_ylabel("ΔAUROC vs B2 (95% CI)")
    ax[0].set_title("A  Is the D period special?  (234 in blue)", loc="left", color=INK)
    ax[0].grid(axis="x", visible=False)
    for j, (k, comp, col) in enumerate((("F1", "B2+F1 vs B2", BLUE), ("F2", "B2+F2 vs B2", ORANGE))):
        ds = [x["delta"] for x in cal[k]["draws"]]
        xs = j + (np.arange(len(ds)) - (len(ds) - 1) / 2) * 0.035
        ax[1].plot(xs, ds, "o", color=NULLC, ms=5, mec="white", mew=0.8,
                   label="permuted copies (10 draws)" if j == 0 else None)
        ax[1].plot([j - 0.22, j + 0.22], [p3[comp]["delta"]] * 2, color=col, lw=2.4,
                   label=f"observed {'H1' if k == 'F1' else 'H2'}")
    ax[1].axhline(0, color=INK, lw=0.8)
    ax[1].set_xticks([0, 1])
    ax[1].set_xticklabels(["F1 (6 features)", "F2 (2 features)"])
    ax[1].set_xlim(-0.6, 1.6)
    ax[1].set_ylabel("ΔAUROC vs B2")
    ax[1].set_title("B  Label-free calibration", loc="left", color=INK)
    ax[1].grid(axis="x", visible=False)
    ax[1].legend(fontsize=7.5, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(C.FIGURES, "fig5_period_scan_and_calibration.png"))
    plt.close(fig)


def main():
    os.makedirs(C.FIGURES, exist_ok=True)
    fig_controls()
    if os.path.exists(os.path.join(C.TABLES, "p3_deltas.tsv")):
        fig_forest()
    if os.path.exists(os.path.join(C.TABLES, "p3_h3.json")):
        fig_h3()
    fig_map()
    if os.path.exists(os.path.join(C.TABLES, "p4_calibration.json")) and \
            os.path.exists(os.path.join(C.TABLES, "p4_period_scan.json")):
        fig_calibration()
    print("figures written")


if __name__ == "__main__":
    main()
