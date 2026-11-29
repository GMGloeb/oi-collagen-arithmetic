"""Red-team shared code: independent feature build and blocked-CV logistic regression.

Independent of results/code/*: uses rt01_units.tsv (own unit table) and rt02_features (own Ramanujan code).
Inner CV for the penalty uses its own block-to-fold assignment (not sklearn GroupKFold) and its own scaler.
"""
import os
import warnings

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression

from rt02_features import enc, helix, share, window

HERE = os.path.dirname(os.path.abspath(__file__))
C_GRID = np.logspace(-3, 2, 11)
ALTS = ["C", "D", "E", "R", "S", "V", "W"]


def ns_basis(x, knots):
    """Natural cubic spline basis (truncated-power form with linear tails), K knots -> K-1 columns incl. x."""
    K = len(knots)
    xi = np.asarray(knots, float)

    def d(k):
        return (np.clip(x - xi[k], 0, None) ** 3 - np.clip(x - xi[-1], 0, None) ** 3) / (xi[-1] - xi[k])
    return np.column_stack([x] + [d(k) - d(K - 2) for k in range(K - 2)])


def position_table():
    """Per (gene, triplet): primary F1 (6), F2 (sin/cos 234), B2 context (20)."""
    rows = []
    for g in ("COL1A1", "COL1A2"):
        s = helix(g)
        e_pro, e_chg = enc(s, "pro"), enc(s, "charge")
        for t in range(1, 339):
            r = {"gene": g, "triplet": t}
            lo, hi = window(t, 12)
            for name, e in (("pro", e_pro), ("charge", e_chg)):
                for q in (3, 6, 9):
                    v = share(e[lo:hi], q)
                    r[f"F1_{name}_q{q}"] = 0.0 if np.isnan(v) else v
            hp = 3 * (t - 1) + 1
            ph = ((hp - 1) % 234) / 234
            r["F2_sin"], r["F2_cos"] = np.sin(2 * np.pi * ph), np.cos(2 * np.pi * ph)
            for k in range(-2, 3):
                tt = t + k
                for j, lab in ((1, "X"), (2, "Y")):
                    aa = s[3 * (tt - 1) + j] if 1 <= tt <= 338 else "-"
                    r[f"ctx{k}{lab}_pro"] = float(aa == "P")
                    r[f"ctx{k}{lab}_chg"] = 1.0 if aa in "KR" else (-1.0 if aa in "DE" else 0.0)
            rows.append(r)
    return pd.DataFrame(rows)


F1 = [f"F1_{n}_q{q}" for n in ("pro", "charge") for q in (3, 6, 9)]
F2 = ["F2_sin", "F2_cos"]


def build():
    u = pd.read_csv(os.path.join(HERE, "rt01_units.tsv"), sep="\t")
    u = u[u.phase == 0].reset_index(drop=True)
    pt = position_table()
    u = u.merge(pt, on=["gene", "triplet"], how="left")
    u["a2"] = (u.gene == "COL1A2").astype(float)
    for a in ALTS:
        u[f"alt_{a}"] = (u.alt_aa == a).astype(float)
    Bs = ns_basis(u.helix_pos.to_numpy() / 1014.0, np.array([1, 202.8, 405.6, 608.4, 811.2, 1014]) / 1014.0)
    spl = []
    for i in range(Bs.shape[1]):
        u[f"s{i}_a1"] = Bs[:, i] * (1 - u.a2)
        u[f"s{i}_a2"] = Bs[:, i] * u.a2
        spl += [f"s{i}_a1", f"s{i}_a2"]
    u["dist_end"] = np.minimum(u.helix_pos - 1, 1014 - u.helix_pos).astype(float)
    u["block_id"] = u.gene + ":" + u.block.astype(str)
    ctx = [c for c in pt.columns if c.startswith("ctx")]
    b0 = ["a2"] + [f"alt_{a}" for a in ALTS]
    b1 = b0 + spl + ["dist_end"]
    b2 = b1 + ctx
    return u, {"B0": b0, "B1": b1, "B2": b2, "B2+F1": b2 + F1, "B2+F2": b2 + F2, "B0+F2": b0 + F2}


def labelled(u, scheme="primary"):
    if scheme == "primary":
        d = u[u.cls.isin(["POS_only", "POP_only"])].copy()
        d["y"] = (d.cls == "POS_only").astype(int)
    elif scheme == "S3":
        d = u[u.cls.isin(["POS_only", "POP_only", "overlap"])].copy()
        d["y"] = (d.cls == "POS_only").astype(int)
    else:
        raise ValueError(scheme)
    return d


def _fit(X, y, C):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = LogisticRegression(C=C, solver="lbfgs", max_iter=10000)
        m.fit(X, y)
    return m


def _std(Xtr, Xte):
    mu, sd = Xtr.mean(0), Xtr.std(0)
    sd[sd == 0] = 1.0
    return (Xtr - mu) / sd, (Xte - mu) / sd


def choose_C(X, y, groups, seed=0, n_inner=5):
    """Own inner block CV: blocks shuffled with a fixed seed and dealt to 5 folds; mean log-loss per C."""
    ub = np.array(sorted(set(groups)))
    perm = np.random.default_rng(seed).permutation(len(ub))
    f_of = {ub[i]: k % n_inner for k, i in enumerate(perm)}
    f = np.array([f_of[g] for g in groups])
    scores = np.zeros(len(C_GRID))
    for k in range(n_inner):
        tr, te = f != k, f == k
        if len(set(y[tr])) < 2 or te.sum() == 0:
            continue
        Xa, Xb = _std(X[tr], X[te])
        for j, C in enumerate(C_GRID):
            p = np.clip(_fit(Xa, y[tr], C).predict_proba(Xb)[:, 1], 1e-12, 1 - 1e-12)
            scores[j] += -np.mean(y[te] * np.log(p) + (1 - y[te]) * np.log(1 - p)) / n_inner
    return float(C_GRID[int(np.argmin(scores))])


def fit_predict(Xtr, ytr, gtr, Xte, C=None, seed=0):
    if C is None:
        C = choose_C(Xtr, ytr, gtr, seed=seed)
    Xa, Xb = _std(Xtr, Xte)
    return _fit(Xa, ytr, C).predict_proba(Xb)[:, 1], C


def outer_folds(block_ids, r):
    ub = np.array(sorted(set(block_ids)))
    perm = np.random.default_rng(1000 + r).permutation(len(ub))
    f_of = {ub[i]: k % 10 for k, i in enumerate(perm)}
    return np.array([f_of[b] for b in block_ids])


def cv_oof(d, cols, r, fixed_C=None):
    """One repeat of 10-fold block CV. fixed_C: None (inner CV), float, or array of per-fold C values."""
    X = d[cols].to_numpy(float)
    y = d.y.to_numpy()
    g = d.block_id.to_numpy()
    f = outer_folds(g, r)
    p = np.full(len(y), np.nan)
    Cs = []
    for k in range(10):
        te = f == k
        Ck = None if fixed_C is None else (fixed_C if np.isscalar(fixed_C) else fixed_C[k])
        p[te], C = fit_predict(X[~te], y[~te], g[~te], X[te], C=Ck, seed=r * 10 + k)
        Cs.append(C)
    return p, Cs


def auc(y, p):
    R = rankdata(p)
    pos = y == 1
    n1, n0 = pos.sum(), (~pos).sum()
    return (R[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def block_boot(d, B=1000, seed=5):
    rng = np.random.default_rng(seed)
    g = d.block_id.to_numpy()
    genes = np.array([b.split(":")[0] for b in g])
    ub = {c: sorted(set(g[genes == c])) for c in ("COL1A1", "COL1A2")}
    idx = {b: np.flatnonzero(g == b) for b in set(g)}
    out = []
    for _ in range(B):
        parts = []
        for c in ("COL1A1", "COL1A2"):
            for j in rng.integers(0, len(ub[c]), len(ub[c])):
                parts.append(idx[ub[c][j]])
        out.append(np.concatenate(parts))
    return out


def delta_ci(y, PA, PB, boots):
    """PA, PB: lists of OOF prediction vectors (one per repeat). Returns point, CI, two-sided p (prereg form)."""
    point = np.mean([auc(y, a) - auc(y, b) for a, b in zip(PA, PB)])
    bs = np.array([np.mean([auc(y[ix], a[ix]) - auc(y[ix], b[ix]) for a, b in zip(PA, PB)]) for ix in boots])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    p = min(1.0, 2 * min(np.sum(bs <= 0) + 1, np.sum(bs >= 0) + 1) / (len(bs) + 1))
    return float(point), float(lo), float(hi), float(p)
