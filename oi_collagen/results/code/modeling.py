"""Model fitting, blocked cross-validation, block bootstrap — exactly as fixed in prereg.md §5–7."""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import rankdata
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegressionCV
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

C_GRID = np.logspace(-3, 2, 11)
N_REPEATS = 20
N_FOLDS = 10
N_BOOT = 2000
BOOT_SEED = 7
EPS = 1e-12


def make_folds(block_ids: np.ndarray, repeat: int) -> np.ndarray:
    """Fold index per unit: shuffle unique development blocks with default_rng(1000 + r); fold = rank mod 10."""
    blocks = np.array(sorted(set(block_ids)))
    rng = np.random.default_rng(1000 + repeat)
    perm = rng.permutation(len(blocks))
    fold_of = {blocks[i]: k % N_FOLDS for k, i in enumerate(perm)}
    return np.array([fold_of[b] for b in block_ids])


def fit_lr(X, y, groups):
    n_inner = min(5, len(set(groups)))
    splits = list(GroupKFold(n_splits=n_inner).split(X, y, groups))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=ConvergenceWarning)
        warnings.simplefilter("ignore", category=FutureWarning)
        warnings.simplefilter("ignore", category=UserWarning)
        m = make_pipeline(StandardScaler(),
                          LogisticRegressionCV(Cs=C_GRID, cv=splits, penalty="l2", solver="lbfgs", max_iter=10000,
                                               scoring="neg_log_loss", refit=True))
        m.fit(X, y)
    return m


def fit_gbt(X, y, groups, seed):
    m = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.05, max_leaf_nodes=8, min_samples_leaf=20,
                                       l2_regularization=1.0, random_state=seed)
    m.fit(X, y)
    return m


def _one_repeat(X, y, blocks, groups, r, model):
    folds = make_folds(blocks, r)
    p = np.full(len(y), np.nan)
    for k in range(N_FOLDS):
        te = folds == k
        tr = ~te
        if te.sum() == 0:
            continue
        if model == "lr":
            m = fit_lr(X[tr], y[tr], groups[tr])
        else:
            m = fit_gbt(X[tr], y[tr], groups[tr], seed=1000 + r)
        p[te] = m.predict_proba(X[te])[:, 1]
    return p


def cv_predict(df: pd.DataFrame, cols: list[str], y: np.ndarray, model: str = "lr", n_jobs: int = 2) -> np.ndarray:
    """Out-of-fold P(POS) for each repeat: array (N_REPEATS, n)."""
    X = df[cols].to_numpy(dtype=float)
    X = np.nan_to_num(X, nan=0.0)
    blocks = df.block_id.to_numpy()
    out = Parallel(n_jobs=n_jobs)(delayed(_one_repeat)(X, y, blocks, blocks, r, model) for r in range(N_REPEATS))
    return np.vstack(out)


def fit_full(df, cols, y, model="lr"):
    X = np.nan_to_num(df[cols].to_numpy(dtype=float), nan=0.0)
    if model == "lr":
        return fit_lr(X, y, df.block_id.to_numpy())
    return fit_gbt(X, y, df.block_id.to_numpy(), seed=1000)


def predict(m, df, cols):
    X = np.nan_to_num(df[cols].to_numpy(dtype=float), nan=0.0)
    return m.predict_proba(X)[:, 1]


# ---------- metrics ----------
def auc_rows(y: np.ndarray, P: np.ndarray) -> np.ndarray:
    """AUROC for each row of P (repeats x n) via Mann-Whitney ranks (ties averaged)."""
    P = np.atleast_2d(P)
    pos = y == 1
    n1, n0 = pos.sum(), (~pos).sum()
    if n1 == 0 or n0 == 0:
        return np.full(P.shape[0], np.nan)
    R = rankdata(P, axis=1)
    return (R[:, pos].sum(axis=1) - n1 * (n1 + 1) / 2) / (n1 * n0)


def average_precision(y, s):
    """Average precision, identical to sklearn.metrics.average_precision_score (checked to 2e-16 incl. ties)."""
    order = np.argsort(-s, kind="mergesort")
    y, s = y[order], s[order]
    idx = np.r_[np.flatnonzero(np.diff(s)), len(s) - 1]
    tps = np.cumsum(y)[idx]
    fps = idx + 1 - tps
    if tps[-1] == 0:
        return np.nan
    prec = tps / (tps + fps)
    rec = tps / tps[-1]
    return float(np.sum(np.diff(np.r_[0.0, rec]) * prec))


def auprc_pop(y, p):
    """Average precision with POP (y == 0) as the positive class; score = 1 - p."""
    return average_precision(1 - np.asarray(y), 1 - np.asarray(p))


def logloss(y, p):
    p = np.clip(p, EPS, 1 - EPS)
    return float(-np.mean(y * np.log(p) + (1 - y) * np.log(1 - p)))


def brier(y, p):
    return float(np.mean((p - y) ** 2))


def calibration(y, p):
    import statsmodels.api as sm
    p = np.clip(p, 1e-6, 1 - 1e-6)
    lp = np.log(p / (1 - p))
    try:
        slope = sm.GLM(y, sm.add_constant(lp), family=sm.families.Binomial()).fit().params[1]
        inter = sm.GLM(y, np.ones((len(y), 1)), family=sm.families.Binomial(), offset=lp).fit().params[0]
    except Exception:
        slope, inter = np.nan, np.nan
    return float(inter), float(slope)


def summarize(y, P):
    aucs = auc_rows(y, P)
    rows = []
    for r in range(P.shape[0]):
        ci, cs = calibration(y, P[r])
        rows.append({"auroc": aucs[r], "auprc_pop": auprc_pop(y, P[r]), "logloss": logloss(y, P[r]),
                     "brier": brier(y, P[r]), "cal_intercept": ci, "cal_slope": cs})
    d = pd.DataFrame(rows)
    return {k: float(v) for k, v in d.mean().items()} | {"auroc_sd_repeats": float(d.auroc.std())}


def block_index(df: pd.DataFrame):
    """Per chain: list of index arrays, one per block."""
    out = {}
    for g, sub in df.groupby("gene"):
        out[g] = [np.flatnonzero((df.block_id == b).to_numpy()) for b in sorted(sub.block_id.unique())]
    return out


def bootstrap_indices(df: pd.DataFrame, n_boot=N_BOOT, seed=BOOT_SEED):
    rng = np.random.default_rng(seed)
    bi = block_index(df)
    idxs = []
    for _ in range(n_boot):
        parts = []
        for g in sorted(bi):
            blocks = bi[g]
            pick = rng.integers(0, len(blocks), size=len(blocks))
            parts.extend(blocks[i] for i in pick)
        idxs.append(np.concatenate(parts))
    return idxs


def delta_auc(y, PA, PB, boot_idx):
    """ΔAUROC = A − B: point estimate (mean over repeats), bootstrap CI and two-sided p."""
    point = float(np.mean(auc_rows(y, PA) - auc_rows(y, PB)))
    bs = np.empty(len(boot_idx))
    for i, ix in enumerate(boot_idx):
        bs[i] = np.nanmean(auc_rows(y[ix], PA[:, ix]) - auc_rows(y[ix], PB[:, ix]))
    bs = bs[~np.isnan(bs)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    B = len(bs)
    p = min(1.0, 2 * min((np.sum(bs <= 0) + 1), (np.sum(bs >= 0) + 1)) / (B + 1))
    return {"delta": point, "ci_lo": float(lo), "ci_hi": float(hi), "p_boot": float(p), "n_boot": int(B)}


def delta_metric(y, PA, PB, boot_idx, fn):
    """Generic Δ for a per-prediction metric fn(y, p) averaged over repeats (no p-value)."""
    def m(ix):
        return np.mean([fn(y[ix], PA[r, ix]) - fn(y[ix], PB[r, ix]) for r in range(PA.shape[0])])
    point = float(m(np.arange(len(y))))
    bs = np.array([m(ix) for ix in boot_idx])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return {"delta": point, "ci_lo": float(lo), "ci_hi": float(hi)}


def holm(pvals: dict) -> dict:
    items = sorted(pvals.items(), key=lambda kv: kv[1])
    m = len(items)
    adj = {}
    running = 0.0
    for i, (k, p) in enumerate(items):
        a = min(1.0, (m - i) * p)
        running = max(running, a)
        adj[k] = running
    return adj
