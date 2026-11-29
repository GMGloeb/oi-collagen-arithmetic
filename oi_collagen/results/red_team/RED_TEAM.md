# Red-team review — project #3 (collagen I Gly-X-Y arithmetic vs glycine-substitution pathogenicity)

Independent reviewer (had not seen the analyst's reasoning; judged from files only). 2026-11-29 (workspace clock EST;
UTC = EST + 5 h). Research only; not medical advice. Nothing under `raw/`, `derived/` or the analyst's `results/` files was
modified; all red-team code and outputs are in `results/red_team/`.

**Scope note.** Some analyst files changed while this review ran; none were changed by red-team code.
- `code/common.py` grew by 71 bytes at 00:40 EST. Its label, encoding and spline definitions are as reviewed.
- `idea_ledger.csv` and `update_ledger.py` were updated at 01:01; the ledger now carries the E13 result.
- `figures/` gained `fig5`.
- The review applies to `tables/` as computed. The REPORT.md audited here is the 00:09 draft.

## (a) Verdict

**The three confirmatory nulls hold up: H1, H2 and H3 are all "not supported".** Independent re-derivation reproduces the
data layer, the holdout, every sampled feature, the out-of-fold metrics, the holdout AUROCs and H3 exactly. No leakage was found.
**The report is not ready to release as written, for four reasons:**
1. Its inference layer, the pre-registered no-refit block bootstrap, is strongly anti-conservative.
2. Two headline interpretations are not supported:
   - "high confidence that no feature adds > ~0.05 AUROC";
   - "local context hurts because extra features overfit".
3. The positive holdout CI for H2 is about half penalty-selection artefact.
4. There are 8 rounding errors, 3 false counts or statements, and unsupported claims (E13, "clean rebuild", runtime,
   `environment.txt`).

There are no critical findings. Nothing found changes a confirmatory verdict.

## (b) Findings (most severe first)

### Major

**M1. The pre-registered bootstrap CIs are badly anti-conservative.** Every "CI excludes 0" statement in the report is unreliable.
- *Evidence*:
  - **My own refit-based null** (`rt05_perm_null.json`): F1/F2 feature vectors were permuted across the 338 triplet
    positions within each chain, then the full CV was re-run with inner-CV penalty selection (3 repeats). The no-refit
    bootstrap CI excluded 0 in **11 of 18** null draws (F2 7/12, F1 4/6). The nominal rate is about 1 in 18.
  - **The analyst's E13** (`tables/p4_calibration.json`, finished 00:58 EST, after REPORT.md was written at 00:09) agrees:
    **8/20** (F1 6/10, F2 2/10).
  - **E12** (`p4_period_scan.json`): 5 of 11 arbitrary periods give CIs that exclude 0, in both directions. Examples:
    p = 150 gives −0.024 (−0.031, −0.017); p = 400 gives +0.066 (+0.024, +0.103).
  - **The null is shifted**, not centred on 0. E13 null mean ΔAUROC is −0.024 for F1 (SD 0.015) and −0.005 for F2
    (SD 0.009). That refit variability is absent from the bootstrap.
  - **Relative to that null**, the observed H2 Δ (+0.019) exceeds all 10 E13 draws (z ≈ 2.8). The observed H1 Δ
    (+0.008) exceeds 9 of 10 (z ≈ 2.0).
- *Consequences*:
  - The confirmatory nulls stand: wider CIs only reinforce them.
  - These claims rest on the bootstrap and should not be read as evidence: S3-H2 (+0.004, +0.053); S8 (−0.014, −0.001);
    E1 "features hurt"; B2 vs B1 "hurts"; the holdout H2 CI (+0.006, +0.110); holdout-GBT H1; the E12 period CIs.
  - The permutation result also means a modest positional signal cannot be ruled out. E12 shows it is not specific to
    D = 234.
- *Fix*:
  - Fill in E13 with its numbers.
  - Label the bootstrap CIs as "conditional on the fitted out-of-fold predictions".
  - Report the refit-permutation comparison next to H1 and H2.
  - Replace "if anything, too narrow" with "too narrow (8/20 null CIs exclude 0)".
  - Remove "significant" readings of the sensitivity and exploratory CIs.

**M2. The summary's confidence statement is not supported.** It says: "High that none of the three arithmetic features adds a
*large* amount (> ~0.05 AUROC)".
- *Evidence*:
  - The H2 dev CI upper bound is already 0.057 (`p3_deltas.tsv`), and the holdout upper bound is 0.110.
  - Those CIs are too narrow (M1).
  - With a fixed weak penalty, my refit gives H2 Δ = +0.034 (−0.001, +0.072) (`rt04_refit.json`, C = 100).
  - Centred on the refit null (observed minus E13 null mean), the effects are about +0.024 (H2) and +0.031 (H1).
- *Fix*: say instead that effects up to about 0.07 AUROC cannot be excluded at this sample size (65 dev and 13 holdout POP
  units), and that nothing points to D-phase specifically (E12).

**M3. "Local context hurts (−0.079)" is mainly an artefact of log-loss-based penalty selection, not overfitting.**
- *Evidence* (`rt04b_fixedC_baselines.json`, `rt04_refit.json`, 5 repeats, my own pipeline):
  - B2's AUROC rises steadily as the penalty weakens: 0.625 at C = 0.01, 0.674 at 0.1, 0.699 at 1, 0.724 at 100.
    Overfitting would predict the opposite.
  - Inner CV picks C between 0.003 and 0.1 for B2 in 50 of 50 folds, but mostly 0.3–100 for B1.
  - At equal fixed C, B2 vs B1 is −0.023 to −0.043, and every CI includes 0.
- *Consequences*:
  - H1 and H2 were tested against a baseline whose AUROC is pushed down by about 0.08 by the tuning rule. The
    pre-registered pipeline was nonetheless followed correctly.
  - Part of each ΔAUROC is penalty re-selection. Adding F2 changed the chosen C in 46% of folds, and adding F1 in 26%.
    At B2's own per-fold C, H2 Δ falls from +0.025 to +0.009; H1 stays at about +0.005.
- *Fix*:
  - Rewrite §4.1 and the summary bullet "New (data observation)".
  - Give the B0-based E8 more weight.
  - Report a fixed-C or AUROC-tuned sensitivity analysis, labelled post hoc.

**M4. The holdout H2 Δ of +0.043 (+0.006, +0.110) is about half penalty artefact.** The summary quotes it without a caveat.
- *Evidence*:
  - The final B2+F2 model chose C = 100, the top of the grid and almost unpenalised; its spline coefficients reach 15 SD
    units. B2 chose C = 0.1 (`p3_results.json` → `final_model_coefficients`).
  - My code reproduces the reported holdout AUROC of 0.8215 exactly at C = 100.
  - At the same penalty as B2 (C = 0.1), the holdout Δ is +0.020. With my own inner CV it is +0.019 (`rt06_holdout_diag.json`).
  - This diagnostic re-scores only the pre-registered models. It opens no new hypothesis and cannot change a verdict,
    because H2 already fails the dev criteria.
- *Fix*: add a caveat in the summary and §4.2, and report the selected C values.

**M5. Some claims have no supporting files.**
- **E13 was cited before it existed.** The summary, §7 and §11 state its conclusion, but `p4_calibration.json` was written
  49 minutes after REPORT.md.
- **"A clean rebuild from the raw data reproduced every table (§8, triple check)"**:
  - There is no log entry and no artefact for it, and §8 is still a placeholder.
  - `results/environment.txt` does not exist, and `run_all.py` writes it only at the end of a full run. So a full
    `run_all.py` has not completed.
- **"About 40 minutes on 2 cores"** contradicts the `run_all.py` docstring ("about 25 minutes"). P3 alone took 855 s and
  E13 took about 50 minutes.
- *Fix*: run `run_all.py` end to end, log the runtime and `environment.txt`, then state it — or delete the claim.

### Minor

- **m1. A false statement in §4.3.** "S3 is the only analysis whose CI excludes 0" is wrong. S8 (−0.014, −0.001) and
  holdout-GBT H1 (−0.248, −0.029) also exclude 0 (`p3_deltas.tsv`).
- **m2. Ledger count and numbering.**
  - §5 says "16 exploratory or red-team entries". The ledger has 12 (E1–E10, E12, E13) out of 19 rows.
  - **E11 is missing** from the ledger, the log, the code and the report. Explain it or renumber; the protocol requires every
    test to be logged.
- **m3. Rounding errors.** Eight are listed in (d). Most are double rounding from the 4-decimal values in the log.
- **m4. Citations.**
  - "Mainardi 2007": per Crossref the first author is **Pattini** (Pattini L, Cerutti S, Mainardi LT).
  - "~90% accuracy in α1" (Bodian 2008) is not in the abstract and not recorded in `literature_checks.md`. Mark it
    UNVERIFIED or remove it.
  - "Lethal α2 clusters along two-thirds of the chain" (Marini 2007) is not in the abstract, which is the only part read.
    The abstract says "eight regularly spaced clusters along the chain".
  - Saying the regional, non-periodic H3 pattern "matches" that description is an overreach.
  - Verified correct: Pagnamenta 2025 (UK Biobank, reduced penetrance), Marini 2007 counts and regions, and the Sałacińska,
    Xiao, Makeev and Bodian bibliographic records.
- **m5. Label provenance: PM2 is not discussed.** §1 covers ACMG PM1. It omits **PM2** (absence from population databases),
  which ties "POS-only" directly to "absent from gnomAD", so the contrast is partly circular by construction. Add it.
- **m6. No buffer between CV blocks.** About 12% of CV test units, and 10% of holdout units, sit within 1 triplet of a
  training unit (`rt08_adjacency.json`). B2 and F1 windows straddle those boundaries. Any bias would favour features that
  encode position, so it does not threaten the nulls. Suggest a 1-block buffer as a sensitivity analysis.
- **m7. Prereg and log bookkeeping.**
  - The amendments table is empty, although post-freeze changes exist:
    - the aborted first P3 run and the AP re-implementation (logged only in the research log);
    - holdout evaluation of GBT and of B3, which go beyond prereg §6's one evaluation per primary model;
    - post-hoc H3 checks (these are labelled).
  - There are no CP4 or P5 log entries.
  - 17 of 19 ledger rows carry the same timestamp, 04:23Z. That includes E8, whose motivation ("B2 < B0 in P3") needs P3
    output, and P3 tables were written from 04:36Z. The before-test ordering cannot be checked; record real times.
- **m8. PC1 gate.** It passed via amendment A1, made after the literal check failed (0.9868 < 0.99). This is well documented
  and defensible, since the protocol calls PC1 an implementation check. Still, say "PC1 failed as written" in the summary.
- **m9. An UNVERIFIED constant in the confirmatory lane.** S7 uses p = 232.3, which `literature_checks.md` marks
  UNVERIFIED; the protocol keeps such values out of that lane. It is only a sensitivity analysis, but note it.
- **m10. Wording.**
  - §6.1 "any of 4 residue scales, 3 windows" overstates the grid. Only pro+charge at windows 18/36/72 and kd+vol at 36
    were tested.
  - E7 says "p = 233: 2 gap lengths". The two values are 0 (duplicate phases) and 1/233, so there is one non-zero gap
    length. Make it consistent with the p = 234 wording, "(gap 1/78)".
  - "Ala/Ser substitutions are *the ones* carried in the population" overstates it. A+S are 47/78 (60%) of POP-only versus
    294/938 (31%) of POS-only, so say "enriched among".
  - "DFT bin width is 8.9× the frequency spacing of periods 230–236" compares the bin with the whole 230–236 span.
    Adjacent integer periods are about 54× closer than one bin.
- **m11. Secondary metrics not reported.** ΔAUPRC and calibration for the F models are computed but not reported in §4.2.
  - ΔAUPRC CIs exclude 0 in S1-H2 (+0.006, +0.081), S3-H1 (+0.001, +0.048) and S3-H2 (+0.0003, +0.071).
  - Report them, with the M1 caveat.
- **m12. H3 design limits.** These are not errors in `p3_h3.py`, which I re-implemented with identical results.
  - The variance-normalised max-energy statistic is deflated by low-pass clustering: observed T is in the lower tail,
    p ≈ 0.002.
  - The power check used idealised period-39/26 marks on all sites, which overstates power against a realistic 8-cluster
    pattern.
  - The bootstrap arg-max CI touches the lower search bound (20), so the period is unidentified.
  - Say this in §4.4.
- **m13. Manifest and file bookkeeping.**
  - "All 68 entries of MANIFEST.sha256 verify": in this workspace 21 entries are present (all OK) and 47 are absent (the
    other project). The 68/68 figure relies on the owner's machine; say so.
  - `environment.txt` is missing.
  - `site_features.tsv` stores NaN, not 0, for 6 zero-variance charge windows. They are zero-filled at fit time, which
    matches the prereg in effect; document it.

**Checked, no issue:**
- **Data and splits:**
  - unit and class construction and the holdout (exact);
  - dev and holdout blocks are disjoint, and no out-of-fold unit lies in a holdout block;
  - all units at a triplet share a block, hence a fold.
- **Features:**
  - F1, F2 and B features are built from sequence and position only; no labels enter them;
  - nothing is fitted on the holdout.
- **Inference:** Holm; the prereg fold rule, C grid and bootstrap scheme.
- **Confounds:** gnomAD allele number varies by less than 4% along the helix, so coverage is not a positional confound.
- **Prereg files:** the prereg and pc_spec SHA-256 match the log.
- **Content:** no clinical or patient-level statements found.
- **X/Y-glycine exclusion:** it was pre-registered before modelling and removes 10 gnomAD-only units, none of them P/LP.
- **One bug found in my own code:** my first lethal-tag parser wrongly flagged "Stickler syndrome type 2". I fixed it;
  the analyst's parser is correct.

## (c) Independent re-computations

| Quantity | Report / analyst value | Red-team value | Match |
|---|---|---|---|
| Helix missense units (ClinVar ∪ gnomAD) | 1,139 | 1,139 | yes |
| Gly-X-Y (phase-0) units | 1,127 | 1,127 | yes |
| POS-only / POP-only / overlap (α1, α2) | 938 (430, 508) / 78 (12, 66) / 80 (24, 56) | same | yes |
| VUS/conflicting / other / X-Y Gly | 22 / 9 / 12 | 22 / 9 / 12 | yes |
| Holdout blocks α1; α2 | {0,20,21,22,26,31,32}; {10,11,15,17,22,29,30} | same | yes |
| Dev / holdout POS-only:POP-only | 726:65 / 212:13 | same | yes |
| S1 dev POS; S4 dev POP | 670; 20 | 670; 20 | yes |
| gnomAD-observed Gly-X-Y also P/LP | 80/158 (51%) | 80/158 (50.6%) | yes |
| Singletons: all / POP-only / overlap | 66.5% / 69% / 64% | 66.5% / 69.2% / 63.8% | yes |
| Transition fraction POS-only / POP-only / overlap | 0.53 / 0.42 / 0.76 | 0.531 / 0.423 / 0.763 | yes |
| Highest-AC unit | COL1A1 p.Gly906Ser, AC 214 (X/Y Gly) | same | yes |
| Lethal tags among POS: α1 specific/any; α2 | 50/63; 35/58 | 50/63; 35/58 | yes |
| PC3 lethal-specific α1 1–200 vs 201–1014 | 8/150 vs 42/304 | 8/150 vs 42/304 | yes |
| F1, 600 random cells (all encodings, windows, q) | site_features.tsv | max abs diff 1.9e-15 (0 cells > 1e-9) | yes |
| Primary F1 (6 features × 791+ units) | site_features.tsv | max abs diff 6.7e-16 | yes |
| F2 sin/cos; B2 context (200 rows) | site_features.tsv | 1.1e-16; 0 | yes |
| PC1 full-helix q=3 share (α1, α2) | 0.9868, 0.9868 | 0.9868, 0.9868 | yes |
| PC1 min window share w18/w36/w72 | 0.805/0.890/0.885 (α1); α2 w72 0.941 | same | yes |
| PC2 α1 KD at p=234: R1, R2, F2, L | 1.678, 1.307, 102.80, 274.96 | same (≤1e-13) | yes |
| PC2 α2 KD at p=234: R1, R2, F2, L | 1.032, 1.286, 124.52, 326.68 | same | yes |
| OOF mean AUROC B0 / B1 / B2 / B2+F1 / B2+F2 (sklearn) | 0.7337 / 0.7256 / 0.6468 / 0.6544 / 0.6663 | identical (all 11 models; AUPRC and log-loss also identical) | yes |
| H1 ΔAUROC, CI (own bootstrap RNG) | +0.0076 (−0.039, +0.045), p 0.68 | +0.0076 (−0.036, +0.046), p 0.66 | yes (MC error) |
| H2 ΔAUROC, CI | +0.0195 (−0.017, +0.057), p 0.31 | +0.0195 (−0.019, +0.057), p 0.30 | yes (MC error) |
| B2 vs B1 | −0.079 (−0.137, −0.029) | −0.079 (−0.135, −0.029) | yes |
| Holm-adjusted p (H1, H2) | 0.68, 0.62 | 0.68, 0.62 | yes |
| Independent refit, 5 repeats, own inner CV: AUROC B0/B1/B2/B2+F1/B2+F2 | analyst's first 5 repeats: 0.732/0.719/0.640/0.648/0.668 | 0.731/0.718/0.639/0.643/0.664 | yes |
| Independent refit ΔH1; ΔH2 | +0.008; +0.019 (20 reps) | +0.005 (−0.038, +0.040); +0.025 (−0.018, +0.065) | conclusion holds |
| Holdout AUROC B2+F2 (C=100); B2 (C=0.1); B2+F1 (C=0.1) | 0.8215; 0.7783; 0.7311 | 0.8215; 0.7776; 0.7315 | yes |
| Holdout H2 Δ at equal C / own inner CV | (reported +0.043) | +0.020 / +0.019 | see M4 |
| Refit-null CIs excluding 0 | E13: 8/20 (not in report) | 11/18 | agree (M1) |
| H3: marked/site triplets; T (q) | 32/286; 1.4048 (53) | 32/286; 1.4048 (53); spectrum diff 1e-15 | yes |
| H3 p relabel / block | 0.998 / 0.998 (10,000) | 0.9985 / 0.9980 (2,000) | yes |
| H3 DFT max (q); low-freq share; marks by quarter | 3.857 (24); 0.0527; [1,13,7,11] | same | yes |
| prereg.md / pc_spec.md SHA-256 | 111a472e…62ac3 / 9cb4dbf4…3478 | same | yes |
| MANIFEST.sha256 | "all 68 verify" | 21/21 present OK; 47 absent here | partial |

## (d) Report-number mismatches

| # | Location | Report says | Files say | Source |
|---|---|---|---|---|
| 1 | §4.1 table, B1 log-loss | 0.260 | 0.259 (0.25949) | p3_metrics.tsv |
| 2 | §4.3 S1, H1 CI lower | −0.046 | −0.045 (−0.04549) | p3_deltas.tsv |
| 3 | §4.3 S3, H1 CI upper | +0.034 | +0.033 (0.03345) | p3_deltas.tsv |
| 4 | §4.3 S4, H1 CI upper | +0.054 | +0.053 (0.05346) | p3_deltas.tsv |
| 5 | §3 PC2 KD, R2 α2 p | 0.011 | 0.010 (21/2001 = 0.010495) | p1_controls.json |
| 6 | §3 PC2 KD, harmonic DFT F2 α2 p | 0.003 | 0.002 (5/2001 = 0.002499) | p1_controls.json |
| 7 | §3 PC2 other, R1 α1 KD p | 0.002 | 0.001 (3/2001 = 0.001499) | p1_controls.json |
| 8 | §5 E12, S3 F2-over-15-df-spline CI lower | +0.007 | +0.006 (0.006458) | p4_period_scan.json |
| 9 | §4.3 text | "S3 is the only analysis whose CI excludes 0" | S8 and holdout-GBT H1 also exclude 0 | p3_deltas.tsv |
| 10 | §5 header | "16 exploratory or red-team entries" | 12 (19 rows total; no E11) | idea_ledger.csv |
| 11 | §5 E7 | "p = 233: 233 phases, 2 gap lengths" | gaps {0, 1/233}: one non-zero gap length | p4_explore.json |
| 12 | Summary, §7, §11 (E13) | conclusion stated | file absent at drafting; now F1 6/10, F2 2/10 null CIs exclude 0; null means −0.024 / −0.005 | p4_calibration.json |
| 13 | Reproducibility | "about 40 minutes"; "clean rebuild … reproduced every table"; "environment.txt records versions" | run_all.py says 25 min; no rebuild record; environment.txt absent | run_all.py, results/ |
| 14 | §1 | "All 68 entries of MANIFEST.sha256 verify" | 21 present in workspace (all OK); 68 only per owner-machine log | MANIFEST.sha256, research_log.md |

Every other number in the summary and in the §§1–5 tables and text matches the files at the precision shown. The
`{E13}`, `{E13s}` and `{REDTEAM}` placeholders were ignored as instructed.

## Red-team code

These scripts are in `results/red_team/` and are independent of `results/code/`. Run them in order:
`OMP_NUM_THREADS=1 python3 rt01_data.py` → `rt02_features.py` → `rt03_oof.py` → `rt04_refit.py` →
`rt04b_fixedC_baselines.py` → `rt05_perm_null.py` → `rt06_holdout_diag.py` → `rt07_h3.py` → `rt08_adjacency.py`.
`rt_common.py` holds the shared feature build and blocked-CV code.

Outputs are the matching `*.json`, `*.tsv` and `rt04_oof.npz`. Total compute was about 9 CPU-minutes. I used fewer
repeats than the analyst: 5 CV repeats for the refit, 3 for the permutation null, and 2,000 draws for the H3 nulls.
