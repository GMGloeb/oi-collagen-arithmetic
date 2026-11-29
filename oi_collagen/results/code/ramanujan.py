"""Ramanujan sums, windowed Ramanujan subspaces and projection energies.

Definitions (Vaidyanathan 2014, IEEE TSP 62(16):4145-4157, doi:10.1109/TSP.2014.2331617):
  c_q(n) = sum_{1<=k<=q, gcd(k,q)=1} cos(2*pi*k*n/q)
  S_q    = span{ c_q(n - l) : l = 0..q-1 }, dim S_q = phi(q); the first phi(q) shifts form a basis.
For a length-N window we restrict S_q to n = 0..N-1 and project orthogonally onto that restriction.
For q | N the restricted subspaces are mutually orthogonal and equal sums of DFT bins m = kN/q with
gcd(k,q) = 1 (Vaidyanathan 2014 Part II, doi:10.1109/TSP.2014.2331624); see check_dft_equivalence().
"""
from __future__ import annotations

from functools import lru_cache
from math import gcd

import numpy as np


def totient(q: int) -> int:
    return sum(1 for k in range(1, q + 1) if gcd(k, q) == 1)


@lru_cache(maxsize=None)
def _cq_period(q: int) -> np.ndarray:
    m = np.arange(q)
    ks = np.array([k for k in range(1, q + 1) if gcd(k, q) == 1])
    return np.round(np.cos(2 * np.pi * np.outer(m, ks) / q).sum(axis=1), 8)  # c_q(n) is integer-valued


def ramanujan_sum(q: int, n: np.ndarray) -> np.ndarray:
    n = np.asarray(n)
    return _cq_period(q)[np.mod(n, q)]


@lru_cache(maxsize=None)
def subspace_basis(q: int, N: int) -> np.ndarray:
    """Orthonormal basis (N x r) of S_q restricted to a length-N window. r = phi(q) when N >= q."""
    n = np.arange(N)
    cols = np.column_stack([ramanujan_sum(q, n - l) for l in range(q)])
    U, s, _ = np.linalg.svd(cols, full_matrices=False)
    tol = max(cols.shape) * np.finfo(float).eps * (s[0] if s.size else 1.0) * 1e3
    r = int((s > tol).sum())
    return U[:, :r]


def projection_energy(x: np.ndarray, q: int) -> float:
    B = subspace_basis(q, len(x))
    c = B.T @ x
    return float(c @ c)


def energy_shares(x: np.ndarray, qs=range(1, 25)) -> dict:
    """Mean-removed x; share of non-DC energy captured by the orthogonal projection onto each S_q."""
    x = np.asarray(x, dtype=float)
    x = x - x.mean()
    tot = float(x @ x)
    out = {}
    for q in qs:
        if q > len(x):
            out[q] = np.nan
            continue
        out[q] = projection_energy(x, q) / tot if tot > 0 else np.nan
    return out


def normalized_energy(x: np.ndarray, q: int) -> float:
    """Energy per dimension of S_q relative to the white-noise expectation (=1 under iid noise)."""
    x = np.asarray(x, dtype=float)
    x = x - x.mean()
    N = len(x)
    var = float(x @ x) / (N - 1)
    B = subspace_basis(q, N)
    c = B.T @ x
    return float(c @ c) / (B.shape[1] * var) if var > 0 else np.nan


def check_dft_equivalence(N: int = 36, qs=(3, 6, 9), trials: int = 200, seed: int = 1) -> float:
    """Proposition check: for q | N, ||P_{S_q} x||^2 equals the DFT energy in bins m = kN/q, gcd(k,q)=1.

    Returns the maximum absolute difference over random x (should be ~1e-12).
    """
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(trials):
        x = rng.normal(size=N)
        X = np.fft.fft(x)
        for q in qs:
            assert N % q == 0
            bins = [k * N // q for k in range(1, q + 1) if gcd(k, q) == 1]
            e_dft = float(np.sum(np.abs(X[bins]) ** 2) / N)
            worst = max(worst, abs(e_dft - projection_energy(x, q)))
    return worst


def check_orthogonality(N: int, qs) -> float:
    """Max |<b_i, b_j>| between bases of different S_q restricted to length N."""
    worst = 0.0
    qs = list(qs)
    for i, a in enumerate(qs):
        for b in qs[i + 1:]:
            worst = max(worst, float(np.abs(subspace_basis(a, N).T @ subspace_basis(b, N)).max()))
    return worst


def dft_power_at_period(x: np.ndarray, p: float, harmonics: int = 1) -> float:
    """sum_{h=1..H} |sum_n x_n exp(-2 pi i h n / p)|^2 / N on mean-removed x (non-integer frequencies allowed)."""
    x = np.asarray(x, dtype=float)
    x = x - x.mean()
    n = np.arange(len(x))
    tot = 0.0
    for h in range(1, harmonics + 1):
        z = np.exp(-2j * np.pi * h * n / p) @ x
        tot += float(np.abs(z) ** 2)
    return tot / len(x)
