# Pre-registration — project #3 (collagen I Gly-X-Y arithmetic vs glycine-substitution pathogenicity) — frozen 2026-11-29T04:17Z

Record this file's SHA-256 in `results/research_log.md` when it is frozen. Do not edit sections 1–10 afterwards; append
amendments instead. Written after P0 (counts, label composition) and P1 (positive controls on sequence only, PC3 on α1
lethal tags); before any model fit, before any F1/F2 feature was compared with labels, and before α2 lethal-tag positions
were examined. Research only; not medical advice.

## 1. Hypotheses (protocol §2, with refinements)
- **H1 (local arithmetic context).** Adding the six primary F1 features (Ramanujan-subspace energy shares at q = 3, 6, 9 for
  the proline and charge encodings, 36-residue wild-type window) to baseline B2 improves discrimination between POS-only
  and POP-only helix Gly-X-Y glycine missense units. Measured by ΔAUROC = AUROC(B2 + F1) − AUROC(B2).
- **H2 (global arithmetic position).** Adding F2 (sin 2πφ, cos 2πφ; φ = ((helix_pos − 1) mod 234)/234) to B2 improves the
  same discrimination. ΔAUROC = AUROC(B2 + F2) − AUROC(B2).
- **H3 (secondary, weak labels).** The α2(I) lethal-tag position signal over the 338 triplets has a periodic component
  detectable by a Ramanujan filter bank over periods 20–120 triplets, above both F3 nulls.
  Note recorded before testing: the primary F1 set lies in the q | N case (N = 36), where S_q projection equals DFT-bin
  energy exactly (Proposition, CP1); H1 is therefore equally a test of DFT features.

## 2. Data and inclusion/exclusion
- Inputs: `derived/clinvar_gly_substitutions_COL1A1_COL1A2.tsv` (GRCh38 rows only, as built) and
  `derived/gnomad_v4_gly_substitutions_COL1A1_COL1A2.tsv`; sequences from `raw/uniprot_P02452.json`, `raw/uniprot_P08123.json`;
  helix coordinates from `derived/collagen_I_helix_coordinates.json` (α1 179–1192, α2 91–1104).
- Unit: unique (gene, protein_pos, alt_aa) with `variant_class == missense`, `in_triple_helix == 1`.
- **Refinement:** only glycines at triplet phase 0 ((helix_pos − 1) mod 3 = 0), i.e. the Gly of Gly-X-Y. The 12 units at
  X/Y-position glycines (α1 helix 246, 311, 728; α2 452, 563, 690) are excluded from everything.
- Expected counts (checked in P0): 1,127 phase-0 units; POS-only 938 (α1 430, α2 508), POP-only 78 (α1 12, α2 66),
  overlap 80, VUS/conflicting 22, other 9. Development: 726 POS-only / 65 POP-only; holdout: 212 / 13.

## 3. Labels and outcome metrics
- POS: any ClinVar row for the unit has clinical_significance ∈ {Pathogenic, Likely pathogenic, Pathogenic/Likely pathogenic}.
- POP: summed gnomAD `ac_total` over the unit's rows ≥ 1.
- Primary label: 1 = POS-only, 0 = POP-only. Overlap, VUS/conflicting, other: excluded from fitting (scored descriptively).
- Lethal tags (H3): parsed from ClinVar `PhenotypeList` by `common.lethal_flags` (stricter than `condition_tags_weak`):
  `lethal_any` = a listed condition names OI perinatal lethal / OI type II (incl. IIA–C); `lethal_specific` = lethal_any
  and no other OI type (I, III, IV, normal sclerae) listed. Primary H3 mark: `lethal_specific` on a P/LP row
  (`lethal_specific_plp`).
- Metrics: AUROC (primary); AUPRC with POP-only as the positive class (score 1 − p̂); log-loss; Brier score; calibration
  intercept and slope (logistic recalibration of out-of-fold predictions).

## 4. Fixed parameters
- Residue scales: proline indicator; charge (+1 K/R, −1 D/E, 0 else); Kyte–Doolittle (1982); Zamyatnin (1972) residue
  volume; glycine indicator (controls only). Values in `code/common.py`, sources in `literature_checks.md`.
- F1 windows: W ∈ {6, 12, 24} triplets (18, 36, 72 residues) covering triplets [t − W/2, t + W/2 − 1], clipped to [1, 338]
  (truncation flag recorded; at W = 12, 11 of 338 sites per chain are truncated: triplets 1–6 and 334–338). Window mean removed; energy share = ||P_{S_q} x||² /
  ||x − x̄||² for q = 1…24 (q ≤ window length), orthogonal projection onto the windowed S_q.
- **Primary F1 (6 features):** `f1_pro_w36_q{3,6,9}`, `f1_charge_w36_q{3,6,9}`. Windows with zero variance: share set to 0.
- F2: p = 234 (primary); 232.3 and 233 (sensitivity). Features sin(2πφ), cos(2πφ). No gap/overlap indicator.
- B0: chain indicator (α2) + one-hot substituting residue (reference Ala; levels C, D, E, R, S, V, W).
- B1: B0 + natural cubic spline of helix_pos (5 df; knots 1, 202.8, 405.6, 608.4, 811.2, 1014 on helix_pos/1014), one
  set per chain (interaction with chain), + distance to nearest helix end (min(helix_pos − 1, 1014 − helix_pos)).
- B2: B1 + Pro indicator and charge of X and Y in triplets t − 2 … t + 2 (20 features; 0 outside the helix).
- B3: B2 + indicators α1 helix_pos 1–200, α1 691–823, α1 910–964 (Marini et al. 2007 helical numbering; verified to match
  this pack's helix_pos).
- All features standardised within each training fold.

## 5. Models and comparisons
- Primary model: L2-penalised logistic regression (scikit-learn `LogisticRegression`, lbfgs, max_iter 10,000), C chosen from
  logspace(−3, 2, 11) by inner 5-fold GroupKFold over blocks within the training fold, scoring = log-loss.
- Sensitivity model: `HistGradientBoostingClassifier(max_iter=200, learning_rate=0.05, max_leaf_nodes=8,
  min_samples_leaf=20, l2_regularization=1.0, random_state=seed)`, no tuning.
- Comparisons: B2+F1 vs B2 (H1); B2+F2 vs B2 (H2). Reported but not tested: B0, B1, B2, B3, B3+F1, B3+F2.

## 6. Splits, seeds and holdout
- Blocks: 34 consecutive 10-triplet blocks per chain (block = (triplet − 1) // 10). Holdout (seed 20261128,
  `numpy.random.default_rng`, 7 blocks per chain, COL1A1 drawn first): COL1A1 {0, 20, 21, 22, 26, 31, 32};
  COL1A2 {10, 11, 15, 17, 22, 29, 30}.
- Development CV: 10-fold at block level over the 54 development blocks, repeated 20 times; repeat r shuffles the block list
  with `default_rng(1000 + r)` and assigns fold = rank mod 10. All models in a repeat share folds.
- Holdout: each primary model refit once on all development units (C chosen by inner 5-fold block CV), evaluated once on the
  holdout.
- H3 uses all 338 α2 triplets (a whole-sequence spectral property; holdout blocks cannot be masked without creating
  artificial gaps). This is a stated exception.

## 7. Statistical tests, multiplicity correction and success criteria
- Point estimate: mean over the 20 repeats of the ΔAUROC computed on pooled out-of-fold predictions.
- CI: block bootstrap, 2,000 resamples (seed 7), resampling development blocks with replacement within chain (27 per
  chain); for each resample, ΔAUROC per repeat on the resampled out-of-fold predictions, averaged over repeats; 95%
  percentile interval. Two-sided bootstrap p = min(1, 2·min(#{Δ* ≤ 0}+1, #{Δ* ≥ 0}+1)/(B+1)).
- Holm correction across H1 and H2 (family-wise α = 0.05).
- **Success (per hypothesis):** dev lower 95% bound of ΔAUROC > 0, AND holdout ΔAUROC > 0, AND Holm-adjusted p < 0.05.
- Holdout ΔAUROC reported with a block-bootstrap 95% CI over the 14 holdout blocks (descriptive; 13 POP-only units).
- **H3:** x_t = 1 if any α2 POS unit at triplet t carries `lethal_specific_plp`, else 0 (t = 1…338). Statistic
  T = max over q = 20…120 of the normalised Ramanujan energy E_q = ||P_{S_q}(x − x̄)||² / (φ(q)·var(x)), N = 338.
  Null (a): 10,000 random relabellings of the lethal marks among α2 triplets that carry ≥ 1 POS unit (seed 31).
  Null (b): 10,000 circular block shuffles — random circular rotation, cut into 10-triplet blocks (last block 8), blocks
  permuted (seed 32). One-sided p (+1 correction). H3 supported if p < 0.05 under both nulls. Arg-max period: point
  estimate and 95% percentile CI from 2,000 bootstrap resamples of α2 POS units (seed 33); ratio to 78 triplets and nearest
  78/k (k = 1…4). H3 is not multiplicity-corrected with H1/H2 (secondary).

## 8. Sensitivity analyses (all reported; none changes the confirmatory verdict)
S1 POS restricted to review status "criteria provided" or better (dev 670 / 65). S2 overlap → POS (791 / 65).
S3 overlap → POP (726 / 130). S4 POP restricted to ac ≥ 2 (726 / 20). S5 gradient-boosted trees. S6 B3 as the base
(B3+F vs B3). S7 F2 with p = 232.3 and p = 233. S8 B0 + transition indicator vs B0 (mutational-opportunity covariate).
H3: `lethal_any_plp` mark; `lethal_specific` on any row regardless of significance; DFT periodogram counterpart.
F1 windows 18 and 72 and the KD/volume encodings are exploratory (robustness), not sensitivity analyses of H1.

## 9. What counts as a null or negative result
- H1/H2: failing any of the three success conditions. A dev 95% CI that lies within ±0.02 and includes 0 is reported as
  "no detectable added information (effect, if any, smaller than ~0.02 AUROC)". A CI excluding 0 on the negative side is
  reported as "features hurt (overfitting)".
- H3: p ≥ 0.05 under either null. Because ClinVar lethal tags are noisy, a null is not evidence against the 2007 finding.

## 10. Deviation policy
Any change after freezing goes in the amendments table with its reason and whether outcome data had been seen. Code bugs
found later are fixed, re-run, and logged; both outputs are kept. Exploratory analyses never change the confirmatory verdict.

## Amendments (append-only)

| Date (UTC) | Change | Reason | Made before or after seeing outcome data? |
|---|---|---|---|
| 2026-11-29T04:40Z | P3 bootstrap: `sklearn.metrics.average_precision_score` replaced by an exact re-implementation (`modeling.average_precision`; max abs difference 2e-16 over 2,000 random cases with ties) because the first run was too slow; the first run was stopped and re-run. Cross-validated AUROCs identical to 4 decimals. | Runtime only; no change to any estimator. | During P3; no outcome-dependent change. |
| 2026-11-29T04:40Z | Holdout evaluation also reported for boosted trees and for B0, B1, B3 (beyond §6's one evaluation per primary model). | Descriptive context; these models carry no hypothesis. | Specified in code before the holdout was scored. |
| 2026-11-29T04:45Z | H3: power check with planted period-39/26 marks and a low-frequency-share check added. | To tell a deflated statistic from a bug after observing T in the lower tail (p = 0.998). | After seeing the H3 result; labelled post hoc (ledger E11). |
| 2026-11-29T04:51Z / 05:07Z | Red-team checks E12 (period scan, 15-df spline) and E13 (permuted-feature calibration) added. | Prompted by S3-H2 and by CIs excluding 0 at arbitrary periods. | After seeing P3 results; exploratory only. |
| 2026-11-29T06:06Z | Interpretation: the pre-registered prediction-level block bootstrap CIs are anti-conservative for feature-addition contrasts (E13: 8/20 null copies exclude 0; red team: 11/18). CIs are reported as conditional on the fitted out-of-fold predictions; no verdict depends on a CI excluding 0 except the success criterion, which H1 and H2 fail regardless. | E13 and independent red-team review. | After outcome data; changes interpretation only, not verdicts. |
| 2026-11-29T06:06Z | Interpretation: B2's lower AUROC than B0 is mainly an artefact of log-loss-based penalty selection (red team: at fixed C, B2 vs B1 −0.023 to −0.043, CIs include 0; B2 reaches 0.724 at C = 100), not overfitting. The holdout H2 gain falls from +0.043 to +0.020 at B2's penalty. | Independent red-team review (`red_team/RED_TEAM.md`, M3, M4). | After outcome data; interpretation only. |
| 2026-11-29T06:06Z | S7 uses p = 232.3, which `literature_checks.md` marks UNVERIFIED; it remains a sensitivity analysis only. | Protocol rule on unverified constants. | Noted after the fact. |
