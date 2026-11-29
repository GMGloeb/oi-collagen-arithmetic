# Positive-control specification (written before running P1) — 2026-11-29T03:55Z

Fixes the free choices the protocol leaves open for PC1–PC3. SHA-256 recorded in `research_log.md`.

## Method under test
Orthogonal projection onto the Ramanujan subspace S_q restricted to the analysis window (basis: the q circular shifts of
c_q(n), orthonormalised by SVD; rank φ(q) when N ≥ q). Energy share = ||P_q x||² / ||x − mean(x)||².
Implementation checks run alongside PC1: (i) for q | N, ||P_q x||² equals the DFT energy in bins m = kN/q, gcd(k, q) = 1
(max abs error < 1e-9 over 200 random vectors, N = 36, q ∈ {3, 6, 9}); (ii) bases of S_q, S_q' are orthogonal for q, q' | N.

## PC1
Signal: glycine indicator of each wild-type helix (1014 residues), and every F1 window (18, 36, 72 residues, all 338
sites per chain, truncated at the helix ends). Pass: q = 3 share ≥ 0.99 for both full helices and for every window.

## PC2
Signals: charge (+1 K/R, −1 D/E, 0 otherwise) and Kyte–Doolittle hydrophobicity over each full helix (N = 1014).
Candidate periods p = 230…236 residues. Statistics (each maximised over p):
- **R1 (Ramanujan, exact period):** normalised energy in S_p (energy per dimension / white-noise expectation).
- **R2 (Ramanujan, nested):** normalised energy in ⊕_{d | p, d ∉ {1, 3}} S_d (all periodic content of period p except
  the DC and triplet terms).
- **F1 (DFT, fundamental):** |Σ x_n e^{−2πin/p}|² / N.
- **F2 (DFT, harmonic sum):** Σ_{h=1..12} |Σ x_n e^{−2πihn/p}|² / N.
- **L (reference, Hulmes-style interaction):** charge: −Σ_n q(n) q(n+p); hydrophobicity: Σ_n h(n) h(n+p) (mean-removed).
Null: 2,000 permutations of the 338 (X, Y) residue pairs among triplets, glycines fixed; seed 1128 + chain index.
One-sided permutation p-value with +1 correction.
Pass for a method: in each chain at least one encoding has p < 0.05. Also report the arg-max period, the statistic over
p = 150…320, and resolvability (DFT bin width 1/1014 vs the spacing of 1/230…1/236; principal angles between S_233,
S_234, S_235 at N = 1014).
Gate (protocol §6): PC1 must pass. If R1 and R2 fail and F1 or F2 passes, DFT features replace Ramanujan features in P3,
logged as a prereg amendment before freezing.

## PC3
α1(I) POS units (ClinVar P/LP, all splits; descriptive only). Rate of `lethal_specific_plp` (and `lethal_any_plp`) for
helix positions 1–200 versus 201–1014, with Wilson 95% CIs. Pass (descriptive): rate(1–200) < 0.5 × rate(201–1014).

## Amendments (append-only)

| Date (UTC) | Change | Reason | Before or after seeing PC output? |
|---|---|---|---|
| 2026-11-29T04:13Z | A1. PC1 reported two ways: *literal* (glycine indicator of the wild-type helix, as specified) and *implementation* (indicator of the Gly-X-Y lattice, i.e. residues 1, 4, 7, …, plus an independent FFT recomputation of every q = 3 share). The gate uses the implementation version. | The literal check gave 0.9868 for both full helices (min window 0.805) because each chain carries three glycines at X/Y positions (α1 helix_pos 246, 311, 728; α2 452, 563, 690), so the true glycine signal is not exactly 3-periodic. The lattice indicator gives 1.000000 (error < 1e-13) for every helix and window, and the Ramanujan and FFT shares agree to < 2e-15, so the implementation is exact. | After (the literal check failed; the cause was diagnosed before changing anything). |
