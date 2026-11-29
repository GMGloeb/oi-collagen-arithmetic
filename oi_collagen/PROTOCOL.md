# Protocol #3 — Arithmetic structure of the collagen I helix and glycine-substitution pathogenicity

Version 1.0 · 28 Nov 2026. Read `../PROTOCOL.md` first; the data dictionary is in `AGENT_BRIEF.md`.
Research only. Not medical advice.

## 1. Background the protocol relies on (checked 28 Nov 2026; cite in the report)

**The helix**
- Each collagen I chain has a triple helix of 338 Gly-X-Y triplets (1014 residues).
- COL1A1's helix is residues 179–1192 (UniProt). COL1A2's is 91–1104, derived here from the repeat itself; confirm it against
  the literature.

**OI glycine substitutions** (Marini et al. 2007, *Hum Mutat* 28:209–221, doi:10.1002/humu.20429)
- The consortium compiled 832 independent helical mutations, 682 of them glycine substitutions.
- In α1(I):
  - about one-third of glycine substitutions were lethal, especially when the replacing residue was charged or had a branched
    side chain;
  - substitutions in the first 200 residues were nonlethal;
  - two exclusively lethal regions (helix positions 691–823 and 910–964) line up with major ligand-binding regions.
- In α2(I):
  - mutations were mostly nonlethal (80%);
  - lethal substitutions sat in **eight regularly spaced clusters** that line up with proteoglycan binding sites, which the
    authors took as support for a "regional model".
- **Numbering:** check the paper's helix-position convention against this pack's `helix_pos`
  (= protein_pos − helix_start + 1) before comparing regions.

**The D-period**
- The 67 nm D-period corresponds to about 234 residues per chain; the full helix spans about 4.4 D-periods
  (Hodge–Petruska stagger).
- Charged and hydrophobic residues are distributed with a D periodicity (Hulmes et al. 1973, J Mol Biol, "Analysis of the
  primary structure of collagen for the origins of molecular packing").
- A fit of fibril staining patterns estimated 232.3 ± 0.5 residues per D-period, so treat the residue count as uncertain
  in the range 232–234.
- One recent source gives a 0.4 D overlap zone and a 0.6 D gap zone (PMC4423709). Values differ between sources, so record
  which one you use.
- Hydroxylysines 234 residues apart may form a cross-link that stabilizes the stagger (Doyle et al., "Origins and implications
  of the D stagger in collagen").

**An arithmetic fact worth testing.** 1014 = 2·3·13² and 234 = 2·3²·13, so if the D-period is exactly 234 residues, the helix
is exactly 13/3 D-periods long. (Their greatest common divisor is 78 residues, i.e. 26 triplets.) Because the D-period
estimate ranges from 232 to 234, this exact ratio may be a coincidence of rounding. Test whether anything depends on it
before building on it.

## 2. Questions

**Primary (confirmatory)**
- **H1 (local arithmetic context).** Ramanujan-subspace periodicity features of the wild-type sequence around a site (energies
  at period 3 and its multiples, for residue scales other than glycine) improve discrimination between ClinVar
  pathogenic/likely pathogenic helix glycine missense variants and gnomAD-observed ones, beyond baseline B2.
- **H2 (global arithmetic position).** A site's D-period phase improves the same discrimination beyond baseline B2.

**Secondary (confirmatory, weak labels)**
- **H3.** Positions of α2(I) variants with a lethal tag show a periodic spacing that a Ramanujan filter bank can detect,
  consistent with the reported eight regularly spaced clusters. Estimate the period and compare it with D/k for small k.
  ClinVar's lethal tags are noisy, so a null result for H3 is not evidence against the 2007 finding.

**Exploratory:** the lens sweep in §8.

## 3. Labels (fixed)

**Unit of analysis:** one unique (gene, protein_pos, alt_aa) with `variant_class == missense` and `in_triple_helix == 1`,
taken from `derived/`.

**Classes**
- **POS:** `clinical_significance` is Pathogenic, Likely pathogenic, or Pathogenic/Likely pathogenic, at any review status.
  Sensitivity analysis: review status "criteria provided" or better only.
- **POP:** present in `derived/gnomad_v4_gly_substitutions_COL1A1_COL1A2.tsv` with `ac_total ≥ 1`.
- **Overlap** (in both POS and POP): excluded from both classes in the primary analysis. Sensitivity analyses assign it to
  POS, then to POP.
- **VUS and conflicting classifications:** excluded from model fitting; score them afterwards, descriptively only.

**Label-provenance audit (mandatory, in P0)**
- Under the ACMG/AMP variant-classification rules (Richards et al. 2015, Genet Med; verify), labs can call a variant
  pathogenic partly because it sits in a critical functional domain. Glycine substitutions in the Gly-X-Y helix are the
  textbook case.
- So POS is partly defined by the very property under study. In practice, the primary contrast asks what distinguishes the
  helix glycine substitutions that people in the general population carry. Say this in the report.
- Being in gnomAD does not mean benign: carriers may have mild OI, mosaicism or sequencing artefacts. Report the allele-count
  distribution (the fraction of singletons) and run a sensitivity analysis restricted to POP variants with `ac_total ≥ 2`.

## 4. Baselines (fixed)

| Baseline | Features |
|---|---|
| **B0** | chain + substituting residue |
| **B1** | B0 + helix_pos as a natural cubic spline (5 df, per chain) + distance to the nearest helix end |
| **B2** | B1 + local context: X and Y residues of the site's triplet and the 2 neighbouring triplets on each side, each encoded as a proline indicator and a charge (+1 K/R, −1 D/E, 0 otherwise). Proline at Y stands in for hydroxyproline, which is not in the sequence. |
| **B3** (sensitivity) | B2 + indicators for the 2007 regions: first 200 residues of α1, and α1 691–823 and 910–964. These regions come from overlapping data, so B3 is a published-knowledge ceiling, not an independent test. |

**Mutational opportunity.** A single-nucleotide change to a GGN glycine codon can produce only some amino acids. Tabulate
which residues actually appear in each class, and add transition/transversion (from the VCF alleles) as a B0 sensitivity
covariate. The full codon context is not in the pack; list that as a limitation.

## 5. Number-theoretic features

Fix every free parameter in `prereg.md`. The defaults are below.

**F1: Ramanujan context profile**
- **Encodings:**
  - proline indicator;
  - Kyte–Doolittle hydrophobicity;
  - charge;
  - side-chain volume (cite the scale you use);
  - glycine indicator (positive controls only).
- **Windows:** 18, 36 and 72 residues (6, 12 and 24 triplets), centred on the site's triplet and aligned to triplet
  boundaries. Truncate at the helix ends and record where you did.
- **Method:**
  - remove the mean of each window;
  - compute projection energies onto the Ramanujan subspaces S_q for q = 1…24, using a Ramanujan-sum dictionary fitted by
    least squares or a Ramanujan filter bank (Vaidyanathan 2014, IEEE TSP; Vaidyanathan & Tenneti 2019,
    doi:10.1098/rsta.2018.0446; Tenneti & Vaidyanathan 2019, IEEE TSP 67(2));
  - report each energy as a share of the total non-DC energy.
- **Primary F1 set** (6 numbers): the q = 3, 6 and 9 energy shares for the proline and charge encodings at window 36.
  Everything else is exploratory.
- **Warning:** the mutant-minus-wild-type change at q = 3 on the glycine indicator depends almost entirely on the replacing
  residue, which B0 already contains. Exclude it from H1 and keep it only as a sanity check.

**F2: D-period phase**
- φ = ((helix_pos − 1) mod p) / p, with p = 234 by default; sensitivity analyses use p = 232.3 and p = 233.
- Features: sin(2πφ) and cos(2πφ).
- Optional gap/overlap indicator, used only if you can derive the mapping from residue to zone from a cited structural source
  (e.g. the Orgel et al. 2006 microfibril model; verify), including the telopeptide lengths. Otherwise use sin/cos only.
- The chain register offset (about one residue) is negligible at this scale. Note that, and do not tune it.

**F3: periodicity of positional signals** (for H3 and the exploratory lane)
- Build signals over the 338 triplets of each chain: indicators of POS, POP and lethal tags, and the smoothed POS-vs-POP log-odds.
- Compute their Ramanujan period spectra.
- Compare against two nulls: (a) 10,000 label permutations among the observed sites; (b) circular block shuffles, which keep
  local clustering, so periodicity is not confused with clumping.

## 6. Positive controls (P1); run these before P3

| Control | Test | Pass criterion |
|---|---|---|
| PC1 | Glycine indicator on each wild-type helix | ≥ 99% of non-DC Ramanujan energy at q = 3 (an implementation check) |
| PC2 | Charge and hydrophobicity signals over the whole α1 and α2 helices | The D-periodicity (period 230–236) shows up above a null that shuffles X/Y contents between triplets while keeping glycine fixed. Run the same test with a DFT and compare. S_234 has dimension φ(234) = 72 and the signal covers only 4.33 periods, so report how resolvable the period is. |
| PC3 | Lethal-tag rate for α1 by helix position | Descriptively reproduces the 2007 finding that the first ~200 residues are nonlethal |

**Gate:** PC1 must pass. If PC2 fails for the Ramanujan method but the DFT passes, report that, use DFT-based features as the
alternative F1/F2 in P3, and log the change in `prereg.md` before freezing it.

## 7. Confirmatory analysis (P3)

**Holdout (create in P0)**
- Split each chain's helix into consecutive 10-triplet blocks (34 per chain).
- With seed 20261128, set aside 20% of blocks per chain as the holdout. Use it only to confirm exploratory findings in P4,
  plus one reported evaluation of each primary model.

**Models**
- Primary: L2-penalized logistic regression, with the penalty chosen by inner cross-validation.
- Sensitivity: gradient-boosted trees.

**Cross-validation:** on the development blocks only, 10-fold cross-validation at the block level, repeated 20 times with
fixed seeds. Blocking keeps neighbouring positions out of both the training and test folds, which prevents leakage.

**Metrics**
- Main: ΔAUROC for B2+F1 versus B2 (H1) and B2+F2 versus B2 (H2).
- Also: ΔAUPRC, Δlog-loss and calibration.
- Confidence intervals: 95%, from a block bootstrap (2,000 resamples).

**Success criterion (per hypothesis)**
- The lower 95% bound of ΔAUROC is above 0 in development cross-validation, the holdout ΔAUROC is above 0, and the result
  survives Holm correction across H1 and H2.
- Also report B3 and every sensitivity analysis.

**H3**
- Test statistic: the maximum normalized Ramanujan energy for α2 lethal-tag positions over periods of 20–120 triplets,
  compared with both F3 nulls.
- Report the arg-max period with a bootstrap confidence interval, and its ratio to 78 triplets (234 residues).

## 8. Lens sweep seeds (P2): write at least 6 transfer cards

1. **Number theory / signal processing.** Ramanujan subspaces and nested periodic subspaces, and the divisor lattice of 234
   and 1014 (gcd 78). Does the 13/3 ratio leave an arithmetic signature in where pathogenic sites fall across the five-molecule
   stagger?
2. **Polymer physics and protein folding.** The helix folds as a zipper from the C-terminus towards the N-terminus; this
   predicts a severity gradient, which competes with the regional model. Local stability from host–guest triplet stability
   data could be a feature (read the values from the source paper and cite it).
3. **Population genetics.** Mutational opportunity under the genetic code (GGN codons), and selection inferred from allele
   counts. Is the POP class enriched for small replacing residues (Ala, Ser) beyond what mutation alone predicts?
4. **Crystallography and quasicrystals.** Quasi-hexagonal fibril packing (Hulmes & Miller 1979, Nature 282:878). Model the
   axial stagger as a one-dimensional packing with a nearly rational length ratio (a cut-and-project view). Which helix
   positions share lateral neighbours, and do pathogenic sites cluster in that frame?
5. **Information and coding theory.** Treat Gly-X-Y as a constrained code. Does local redundancy (the entropy of the X/Y
   residues in a window) buffer the effect of a substitution?
6. **Mechanobiology and materials.** Distances to cross-link sites, the MMP cleavage site and integrin-binding motifs, taken
   from the cited literature only, as "functional-geometry" features. Compare with the 2007 ligand-binding regions.
7. **Spatial statistics.** Model pathogenic positions along the helix as a point process (inhomogeneous Poisson versus
   clustered versus near-lattice). Fitting the spacing distribution complements the spectral test in H3.
8. **The other project.** Apply continued-fraction and three-gap reasoning (from #1) to the positions of sites modulo D: for
   p/1014 written as a continued fraction, which convergents organize the stagger?

## 9. Project-specific deliverables (in addition to the master list)

- `results/tables/site_features.tsv`: every site with all baseline and feature columns.
- Figures:
  - positive-control spectra (PC1, PC2);
  - ΔAUROC forest plot for H1, H2 and the sensitivity analyses;
  - α2 period spectrum with its nulls (H3);
  - a map along the helix showing POS, POP and lethal tags, the 2007 regions, and the D-phase.
- In `REPORT.md`, answer H1, H2 and H3 in one sentence each, with numbers.

## 10. Limitations to state in the report

- There is no patient-level severity data (LOVD is not in the pack).
- POS labels are partly defined by the property under study.
- gnomAD presence does not mean benign.
- COL1A2's helix boundary is derived, not annotated.
- ClinVar reflects which labs submit and which conditions they choose.
- The D-period residue count is uncertain (232–234).
- There is no codon-level mutational-opportunity model.
