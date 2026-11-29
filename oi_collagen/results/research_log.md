# Research log — project #3 (collagen I Gly-X-Y arithmetic vs glycine-substitution pathogenicity)

Agent: Claude (Anthropic), working for the folder owner (GMGloeb). All times UTC. Research only; not medical advice.

## 2026-11-29T03:40Z — session start
Read `README.md`, `PROTOCOL.md`, `oi_collagen/AGENT_BRIEF.md`, `oi_collagen/PROTOCOL.md`, templates. Compute environment:
Python 3.13 (see `environment.txt`); the owner's desktop VM lacked scipy, so computation runs in a cloud workspace on a
copy of the pack, and `results/` is copied back into the owner's folder.

## 2026-11-29T03:54Z — CP0 (P0 data audit)
Done
- `MANIFEST.sha256`: all 68 entries OK on the owner's machine; the 16 `oi_collagen/` entries re-verified in the workspace.
- `build_gly_tables.py raw → tmp` rebuild is byte-identical to `derived/` (6/6 files).
- Every count in the brief reproduces: 37,116 ClinVar rows (24 genes); gnomAD 8,923 / 9,445 variants; 1,195 Gly SNVs
  (1,166 missense, 1,079 helix missense, 29 nonsense, 1,195/1,195 reference Gly match); gnomAD 565 rows (532 missense,
  396 helix missense, 33 nonsense).
- Units (gene, protein_pos, alt_aa), helix missense, ClinVar ∪ gnomAD: 1,139. POS-only 938, POP-only 78, overlap 80,
  VUS/conflicting 22, other 9.
- Holdout (seed 20261128, 7 of 34 ten-triplet blocks per chain, COL1A1 drawn first): COL1A1 blocks
  [0, 20, 21, 22, 26, 31, 32], COL1A2 blocks [10, 11, 15, 17, 22, 29, 30]. Dev: 726 POS-only / 65 POP-only;
  holdout: 212 / 13.

Decisions and deviations
- **X/Y-position glycines.** 12 units (6 per chain) are glycines at the X or Y position of a triplet (helix_pos − 1 not
  divisible by 3), e.g. COL1A1 p.Gly906Ser (gnomAD AC 214). They are not the obligatory Gly of Gly-X-Y and none is P/LP.
  Excluded from all analyses (class `XY_gly`); to be written into `prereg.md` §2. Made before any outcome modelling.
- **Lethal tags.** The build script's weak tag fires on "Stickler syndrome type 2" and misses "OI, type IIC". A stricter
  parser (`common.lethal_flags`) defines `lethal_any` (a listed condition is the perinatal-lethal form) and
  `lethal_specific` (lethal form listed and no other OI type listed). Counts only were inspected: among POS units,
  α1 50 specific / 63 any; α2 35 specific / 58 any. Positions not inspected.
- Label provenance: 48% of gnomAD-observed helix Gly substitutions are also ClinVar P/LP (80/168); 65% of gnomAD-observed
  units are singletons (POP-only: 69%). Transition fraction: POS-only 0.53, POP-only 0.42, overlap 0.76.
- Helical numbering verified: helix_pos = protein_pos − 178 (α1) and − 90 (α2) matches published helical numbering
  (Frontiers in Genetics 2021, doi:10.3389/fgene.2021.692978, Table 2: COL1A1 p.Gly995 = helical Gly817; COL1A2
  p.Gly556 = helical Gly466). OMIM 120160 states the convention (position 1 = first Gly of the triple helix).

Next: write PC spec, run positive controls.

## 2026-11-29T03:55Z — PC specification frozen
`pc_spec.md` SHA-256 `e46c8d66f5c130447739400e77128049b87001f0ba9fe062dd3a334aeae9e6f9`, written before running P1.

## 2026-11-29T04:13Z — CP1 (P1 positive controls; details in `tables/p1_controls.json`)
- **PC1** literal check FAILED (q = 3 share 0.9868 per full helix; min window 0.805) because each chain has three X/Y
  glycines. Implementation check PASSED (lattice indicator share 1.000000; Ramanujan vs FFT agreement < 2e-15;
  Proposition q | N ⇒ S_q projection = DFT-bin energy verified to 8e-15). Logged as pc_spec amendment A1 (after seeing
  output). Gate treated as passed on the implementation check. pc_spec.md SHA-256 after amendment:
  `9cb4dbf4fcd9d303aa6af8d32f8988ee2b1dc8eae212c706d1bac62cd3143478`.
- **PC2** (2,000 X/Y-pair shuffles; max over p = 230–236): nested Ramanujan R2 PASSED (α1 KD p = 0.002, α2 KD
  p = 0.0105, both arg-max 234); harmonic DFT F2 PASSED (α1 KD p = 0.001 at 234; α2 KD p = 0.0025 at 235).
  Exact-period Ramanujan R1 failed (α2), DFT fundamental F1 failed, lag-interaction L failed. Charge showed no
  D-periodicity in either chain by any statistic (all p > 0.07). Periods 230–236 are not resolvable: DFT bin width is
  8.9× their frequency spacing and S_233/S_234 share a direction with principal cosine 0.9995. Gate: R2 passed, so no
  switch to DFT features (and the primary F1 features are DFT bins anyway; see Proposition).
- **PC3** PASSED (descriptive): α1 lethal-specific tag rate 8/150 = 5.3% (Wilson 95% CI 2.7–10.2%) at helix positions
  1–200 vs 42/304 = 13.8% (10.4–18.1%) at 201–1014; ratio 0.39 < 0.5. Not zero, unlike the 2007 compilation, as
  expected from gene-level ClinVar condition lists.
Next: lens sweep (transfer cards), freeze prereg.
  (Timestamps of A1 and CP1 corrected to the workspace clock, 04:13Z, before freezing the prereg; the hash above is of the
  corrected file.)

## 2026-11-29T04:17Z — CP2 (lens sweep, triage, pre-registration frozen)
- Literature checked (all DOIs resolved through Crossref; see `literature_checks.md`).
- Eight transfer cards written with predictions before testing (`transfer_cards/T1…T8`). Triage (novelty / testability /
  information value / cost-h): T1 4/5/3/1 (→ H1, S7); T2 1/4/2/0.5; T3 2/4/3/0.5; T4 3/3/3/1; T5 2/5/3/0.5;
  T6 2/4/2/0.5; T7 2/4/3/0.5; T8 3/5/2/0.25. Taken forward to P4 (cheapest decisive first): E1 (T5), E2 (T6), E4 (T3),
  E5 (T7), E6 (T4), E3 (T2), E7 (T8). T1/T8 converge on one falsifiable consequence (H2 insensitive to p).
- **prereg.md frozen 2026-11-29T04:17Z, SHA-256 `111a472e10052563f309f46ab5010f5bba0b53aa609581f8b9799d6521162ac3`.**
  No model had been fitted and no F1/F2 feature compared with labels; α2 lethal-tag positions not yet examined.
Next: P3 confirmatory analysis.

## 2026-11-29T04:50Z — CP3 (confirmatory results; `tables/p3_results.json`, `p3_deltas.tsv`, `p3_metrics.tsv`, `p3_h3.json`)
- Runs: first full P3 run was stopped during bootstrapping (sklearn average_precision too slow); replaced with an exact
  re-implementation (`modeling.average_precision`, max |diff| vs sklearn 2e-16 over 2,000 random cases with ties) and
  re-run. Cross-validated AUROCs of the stopped run and the re-run were identical to 4 decimals (deterministic).
- Baselines (dev CV, 726 POS / 65 POP): B0 0.734, B1 0.726, B2 0.647, B3 0.644. Local context (B2 vs B1) lowers AUROC by
  0.079 (95% CI −0.137 to −0.029): with 65 minority events, 20 extra local features overfit despite the inner-CV penalty.
- **H1 not supported:** ΔAUROC(B2+F1 vs B2) +0.008 (95% CI −0.039 to +0.045), bootstrap p 0.68, Holm p 0.68; holdout
  −0.047 (13 POP units).
- **H2 not supported:** ΔAUROC(B2+F2 vs B2) +0.019 (−0.017 to +0.057), p 0.31, Holm p 0.62; holdout +0.043 (+0.006 to
  +0.110; 13 POP). Sensitivity S3 (overlap → POP; 130 POP) +0.028 (+0.004 to +0.053, unadjusted p 0.025); all other
  sensitivities include 0; S4 and S5 point estimates negative. p = 232.3 / 233 give +0.019 / +0.020 (13/3 exactness
  irrelevant, as predicted by T1/T8).
- **H3 not supported:** α2 lethal-specific marks (32 triplets among 286 POS triplets): max normalised Ramanujan energy
  1.40 at q = 53 (bootstrap arg-max CI 20–90); relabelling p 0.998, block-shuffle p 0.998; DFT counterpart p 0.42 / 0.76.
  Post-hoc checks (after seeing H3): synthetic period-39 / period-26 marks on the same sites give T = 9.1 / 13.6 at the
  right q, so the test has power; the observed T is in the *lower* tail because the marks are concentrated at large scale
  (1 of 32 in the N-terminal quarter; low-frequency share 0.053 vs 0.012 null, p 0.001).
- Deviation: the H3 method checks were added after seeing the H3 result; labelled post hoc.
Next: exploratory lane (ledger written before running), red-team test E12 of the H2 positives.

## 2026-11-29T05:05Z — CP4 (exploratory lane; `tables/p4_explore.json`, `idea_ledger.csv`)
- Ledger predictions for E1–E10 were written at 04:23Z, before any exploratory test ran; E12 (04:51Z) and E13 (05:07Z)
  were added as red-team checks after the confirmatory results and are labelled post hoc.
- E1 entropy/Pro density hurt (−0.020, CI −0.039 to −0.006). E2 functional-site distance +0.013 (−0.004 to +0.030),
  inconclusive. E3 α1 lethal-specific tags rise toward the C-terminus (OR 3.9 over the helix); linear gradient and the
  2007 regions fit equally. E4 Ala/Ser more often at AC ≥ 2 in development (0.42 vs 0.20, p 0.009) but **not on the
  holdout** (0.32 vs 0.33, p 0.70). E5 α2 lethal tags clustered (gap CV 1.69 vs 0.92). E6, E8, E10 null. E7 phase
  structure computed exhaustively. E9: H1 null robust to encoding/window.
- E12 (red team of H2): sinusoids of 11 periods added to B2 give −0.024 to +0.066 (p = 234 ranks 4/11; p = 400 best,
  +0.066). Three arbitrary periods give CIs below 0 and two above, i.e. the bootstrap CIs are not trustworthy for this
  contrast. F2 over a 15-df spline: +0.021 (−0.017 to +0.060).

## 2026-11-29T05:29Z — session interrupted
The owner's usage limit interrupted the session. The E13 calibration job (10 F1 draws done, F2 not started) and the
red-team sub-agent (stopped at its first step) were lost. Nothing else was affected.

## 2026-11-29T05:37Z — resumed; owner asked for all artifacts in one place and a manuscript (.docx)
- E13 restarted with a per-draw checkpoint. Its first F1 draws reproduced the lost run's values exactly (determinism).
- Red-team sub-agent resumed from its saved state.
- All artifacts consolidated into a repo-ready folder `oi-collagen-arithmetic/` (same layout as the data pack; project #1
  files excluded). A clean rebuild (`run_all.py` in that folder, from raw data) was started as verification step 1.
- `common.py`: creates `tables/` and `figures/` if missing (needed for a fresh checkout). `figures.py`: removed an
  in-figure note that overlapped axis labels; added Figure 5 (E12/E13). No analysis code changed.
- **Correction:** the 2007 Ramanujan–Fourier protein paper (doi:10.1055/s-0038-1625380) is by Pattini, Cerutti and
  Mainardi, not Mainardi alone (Crossref record); fixed in `literature_checks.md`, `REPORT.md` and card T1 (citation text
  only; the card's prediction is unchanged).

## 2026-11-29T05:58Z — E13 result (`tables/p4_calibration.json`)
- Permuted F1 copies: mean ΔAUROC −0.024 (range −0.040 to +0.009), 6/10 bootstrap CIs exclude 0. Permuted F2 copies:
  mean −0.005 (−0.016 to +0.011), 2/10 exclude 0. With ~1/20 expected, the prediction-level block bootstrap is
  miscalibrated for feature-addition contrasts of this size (8/20).
- Real F1 above 9/10 copies (empirical one-sided p = 0.18); real F2 above 10/10 (p = 0.09, the minimum with 10 copies).
  **The logged prediction that observed values would fall inside the permuted range failed for H2.** Interpretation,
  using E12: F2 carries some positional information beyond the 5-df spline that random columns lack, but no D-specific
  information. Confirmatory verdicts unchanged (they follow the frozen prereg).

## 2026-11-29T06:05Z — P5 red team received (`red_team/RED_TEAM.md`)
Independent sub-agent (files only; own code in `red_team/rt01–rt08`). Reproduced exactly: data layer and splits, F1/F2/B2
features (≤ 2e-15), all out-of-fold AUROC/AUPRC/log-loss values, Holm, holdout AUROCs, H3. No leakage. Verdicts stand.
Major findings, verified against its output files before acting:
- M1 bootstrap CIs anti-conservative (its refit null: 11/18 null CIs exclude 0; E13: 8/20).
- M2 "no feature adds > 0.05 AUROC" unsupported (weak-penalty H2 +0.034, CI to 0.071).
- M3 B2's deficit vs B0 is mainly log-loss penalty tuning (B2 AUROC 0.625 → 0.724 as C goes 0.01 → 100; B2 vs B1 at
  equal fixed C −0.023 to −0.043, all CIs include 0).
- M4 holdout H2 gain about half penalty artefact (+0.020 at B2's C).
- M5 claims without files (E13 before it existed; rebuild; environment.txt; runtime).
Responses (all logged in `REPORT.md` §8): E11 logged retrospectively in the ledger; prereg amendments appended (frozen
original kept as `prereg_frozen_2026-11-29T0417Z.md`, hash unchanged); REPORT.md is now generated by
`code/make_report.py` from the tables and red-team outputs (no hand-typed numbers; fixes all 8 rounding slips);
`code/values.py` is shared by the report and the manuscript; `literature_checks.md` extended (ACMG PM1/PM2 from
Richards 2015 Table 3; Bodian 2009 for "~90%"; Sałacińska 2021 for "two-thirds").
prereg.md SHA-256 after appending amendments: `688d848949e7fb85333887d841f1e44ccb3cf10428de7925858881f4756fe2c3`.

## 2026-11-29T06:15Z — manuscript
Target journal: Human Mutation (HGVS journal; published the 2007 OI consortium study; review criteria accept null and
negative results). Author guidelines read through search extracts (direct fetch refused): numbered square-bracket
references in order of first citation; self-contained abstract ≤ 300 words without citations; data availability
statement; editable .docx. Manuscript generated by `paper/build/` (docx-js): every number is filled from `values.py`
and every reference string from Crossref metadata (`refs_crossref.json`). Text checked against the WikiProject AI
Cleanup "Signs of AI writing" patterns (the Wikipedia page itself could not be fetched; checked against published
summaries of it and a word/pattern scan). Author, affiliation, funding and conflict statements left for the owner.

## 2026-11-29T06:45Z — final: verification (triple check) and consolidation
1. **Clean rebuild** (`run_all.py` from raw data in the fresh `oi-collagen-arithmetic/` folder): 52.6 minutes on 2 cores
   (P3 1,369 s, period scan 814 s, calibration 573 s). Of 17 output tables, 15 are byte-identical to the working run and
   2 are equal in every value (`p0_audit.json` has one added key; `p3_results.json` differs only in its wall-clock
   `runtime_s`); 0 differ. `verification/rebuild_check.json`, `verification/rebuild_run_all.log`, `environment.txt`.
2. **Independent re-computation**: red-team sub-agent (`red_team/RED_TEAM.md`, table c): every re-computed quantity
   matched.
3. **Number audit**: REPORT.md and the manuscript are generated from the rebuilt tables; `code/audit_numbers.py`
   traces every decimal number to a table value (REPORT: 370/380, the other 10 are DOIs; manuscript: 139/143, the other
   4 are the pre-registered spline knots). `verification/number_audit_*.txt`.
Manuscript values from the rebuilt tables are identical to those from the working run (131/131).
All artifacts of the session are in `oi-collagen-arithmetic/` (repo-ready). Nothing has been pushed to GitHub.
