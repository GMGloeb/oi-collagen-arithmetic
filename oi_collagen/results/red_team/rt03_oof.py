"""Red team step 3a: recompute headline metrics from the analyst's saved out-of-fold predictions.

Uses sklearn.metrics (roc_auc_score, average_precision_score, log_loss) and an independent block bootstrap
(own RNG seed) to check p3_metrics.tsv / p3_deltas.tsv. Also checks that the OOF units are exactly the dev
POS-only / POP-only units of the independent rebuild (rt01_units.tsv) and that no holdout block appears.
"""
import json
import os

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, log_loss, roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
TAB = os.path.abspath(os.path.join(HERE, "..", "tables"))


def main():
    z = np.load(os.path.join(TAB, "p3_oof_primary_lr.npz"), allow_pickle=True)
    u = pd.read_csv(os.path.join(TAB, "p3_oof_primary_units.tsv"), sep="\t")
    mine = pd.read_csv(os.path.join(HERE, "rt01_units.tsv"), sep="\t")
    y = z["y"]
    out = {}
    # --- unit set and labels ---
    dev = mine[(mine.holdout == 0) & mine.cls.isin(["POS_only", "POP_only"])]
    k_mine = set(zip(dev.gene, dev.protein_pos, dev.alt_aa))
    k_oof = set(zip(u.gene, u.protein_pos, u.alt_aa))
    out["oof_units_equal_independent_dev_set"] = k_mine == k_oof
    lab = dict(zip(zip(dev.gene, dev.protein_pos, dev.alt_aa), (dev.cls == "POS_only").astype(int)))
    out["oof_labels_equal_independent"] = bool(all(lab[k] == yy for k, yy in zip(zip(u.gene, u.protein_pos, u.alt_aa), y)))
    out["y_equals_units_cls"] = bool(np.all((u.cls == "POS_only").astype(int).to_numpy() == y))
    hb = {"COL1A1": [0, 20, 21, 22, 26, 31, 32], "COL1A2": [10, 11, 15, 17, 22, 29, 30]}
    out["n_oof_units_in_holdout_blocks"] = int(sum(int(b.split(":")[1]) in hb[b.split(":")[0]] for b in z["block_id"]))
    out["block_id_matches_helix_pos"] = bool(all(int(b.split(":")[1]) == ((hp - 1) // 3) // 10
                                                 for b, hp in zip(u.block_id, u.helix_pos)))
    out["n_pos_n_pop"] = [int(y.sum()), int((y == 0).sum())]
    # --- AUROC etc. per model ---
    met = pd.read_csv(os.path.join(TAB, "p3_metrics.tsv"), sep="\t")
    met = met[met.analysis == "primary_lr"].set_index("model")
    keymap = {"B0": "B0", "B1": "B1", "B2": "B2", "B3": "B3", "B2+F1": "B2_F1", "B2+F2": "B2_F2", "B3+F1": "B3_F1",
              "B3+F2": "B3_F2", "B2+F2[p=232.3]": "B2_F2_p232.3", "B2+F2[p=233]": "B2_F2_p233", "B0+ts": "B0_ts"}
    rows = []
    for m, k in keymap.items():
        P = z[k]
        au = np.array([roc_auc_score(y, P[r]) for r in range(P.shape[0])])
        ap = np.array([average_precision_score(1 - y, 1 - P[r]) for r in range(P.shape[0])])
        ll = np.array([log_loss(y, np.clip(P[r], 1e-12, 1 - 1e-12)) for r in range(P.shape[0])])
        rows.append(dict(model=m, auroc_mine=au.mean(), auroc_analyst=met.loc[m, "auroc"], auprc_pop_mine=ap.mean(),
                         auprc_pop_analyst=met.loc[m, "auprc_pop"], logloss_mine=ll.mean(), logloss_analyst=met.loc[m, "logloss"],
                         auroc_sd_rep_mine=au.std(ddof=1), n_nan=int(np.isnan(P).sum())))
    tab = pd.DataFrame(rows)
    tab.to_csv(os.path.join(HERE, "rt03_oof_metrics.tsv"), sep="\t", index=False)
    out["metrics"] = tab.round(6).to_dict(orient="records")
    # --- deltas: per repeat spread, own bootstrap ---
    blocks = z["block_id"]
    genes = np.array([b.split(":")[0] for b in blocks])
    ublocks = {g: sorted(set(blocks[genes == g])) for g in ("COL1A1", "COL1A2")}
    idx_of = {b: np.flatnonzero(blocks == b) for b in set(blocks)}
    rng = np.random.default_rng(424242)
    B = 2000
    boots = []
    for _ in range(B):
        parts = []
        for g in ("COL1A1", "COL1A2"):
            bl = ublocks[g]
            for j in rng.integers(0, len(bl), len(bl)):
                parts.append(idx_of[bl[j]])
        boots.append(np.concatenate(parts))
    out["n_dev_blocks_per_chain"] = {g: len(v) for g, v in ublocks.items()}

    def auc_mat(yy, P):
        # Mann-Whitney via ranks, rows = repeats
        from scipy.stats import rankdata
        R = rankdata(P, axis=1)
        pos = yy == 1
        n1, n0 = pos.sum(), (~pos).sum()
        return (R[:, pos].sum(1) - n1 * (n1 + 1) / 2) / (n1 * n0)

    dl = pd.read_csv(os.path.join(TAB, "p3_deltas.tsv"), sep="\t")
    dl = dl[dl.analysis == "primary_lr"].set_index("comparison")
    comps = [("B2+F1", "B2"), ("B2+F2", "B2"), ("B2", "B1"), ("B1", "B0"), ("B3", "B2"), ("B0+ts", "B0")]
    drows = []
    for a, b in comps:
        PA, PB = z[keymap[a]], z[keymap[b]]
        per = auc_mat(y, PA) - auc_mat(y, PB)
        bs = np.array([np.mean(auc_mat(y[ix], PA[:, ix]) - auc_mat(y[ix], PB[:, ix])) for ix in boots])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        p = min(1.0, 2 * min(np.sum(bs <= 0) + 1, np.sum(bs >= 0) + 1) / (B + 1))
        c = f"{a} vs {b}"
        drows.append(dict(comparison=c, delta_mine=per.mean(), delta_analyst=dl.loc[c, "delta_auroc"],
                          ci_mine=[lo, hi], ci_analyst=[dl.loc[c, "ci_lo"], dl.loc[c, "ci_hi"]], p_mine=p,
                          p_analyst=dl.loc[c, "p_boot"], per_repeat_sd=per.std(ddof=1), per_repeat_min=per.min(),
                          per_repeat_max=per.max(), boot_sd=bs.std(ddof=1)))
    out["deltas"] = drows
    with open(os.path.join(HERE, "rt03_oof.json"), "w") as f:
        json.dump(out, f, indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
