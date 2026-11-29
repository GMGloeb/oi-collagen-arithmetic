# Agent brief — Gly-X-Y periodicity and OI glycine substitutions (project #3)

## Question
Do number-theoretic periodicity measures (Ramanujan sums / Ramanujan subspaces / nested periodic subspaces,
Vaidyanathan & Tenneti) computed on the collagen I triple helix add information about which glycine substitutions
are pathogenic, or how severe they are, **beyond the known baselines**: chain (α1 vs α2), position along the helix,
and the substituting residue?

Research only. Not medical advice; make no clinical claims about any patient or variant.

## Data in this folder (pulled 28–29 Nov 2026)
`raw/` — untouched downloads
- `clinvar_OI_genes.variant_summary.tsv` — ClinVar `variant_summary.txt.gz` (file dated 23 Nov 2026), filtered to 24 OI genes:
  BMP1 CCDC134 COL1A1 COL1A2 CREB3L1 CRTAP FKBP10 IFITM5 KDELR2 LRP5 MBTPS2 P3H1 P4HB PLOD2 PLS3 PPIB SEC24D SERPINF1
  SERPINH1 SP7 SPARC TMEM38B TENT5A WNT1. 37,116 rows. **Every variant appears twice (GRCh37 and GRCh38): filter on `Assembly`.**
- `uniprot_P02452.{json,fasta}` (COL1A1, 1464 aa, seq v6) and `uniprot_P08123.{json,fasta}` (COL1A2, 1366 aa, seq v7).
- `gnomad_r4_COL1A1.json`, `gnomad_r4_COL1A2.json` — all gnomAD v4 variants in each gene (8,923 and 9,445) from the gnomAD GraphQL API.

`derived/` — built by `build_gly_tables.py` (run: `python3 -I build_gly_tables.py raw derived`)
- `clinvar_gly_substitutions_COL1A1_COL1A2.tsv` — 1,195 single-nucleotide variants at glycine codons on NM_000088 / NM_000089
  (GRCh38 rows only): **1,166 missense (1,079 in the triple helix) and 29 nonsense (Gly→stop)**. Filter on `variant_class`:
  nonsense variants act by a different mechanism (loss of the chain), so keep them out of the periodicity analysis.
  Every reference Gly was checked against the UniProt sequence (1,195/1,195 match).
  Columns include `variant_class`, `helix_pos`, `helix_triplet`, `clinical_significance`, `review_status`, `phenotypes`, `condition_tags_weak`.
- `gnomad_v4_gly_substitutions_COL1A1_COL1A2.tsv` — 565 variants at glycine codons on the canonical transcripts: 532 missense
  (396 in the helix) and 33 nonsense, with exome/genome allele counts. A population-observed comparison set; presence in gnomAD
  does not by itself mean benign.
- `COL1A1_residues.tsv`, `COL1A2_residues.tsv` — per-residue sequence with helix position and triplet phase.
- `collagen_I_helix_coordinates.json` — COL1A1 helix 179–1192, COL1A2 helix 91–1104 (338 Gly-X-Y triplets each).
- `build_summary.json` — counts.

## Caveats you must carry through
1. **COL1A2 helix boundary is derived, not annotated.** UniProt annotates the COL1A1 triple-helical region (179–1192) but no longer
   annotates COL1A2's. The script finds the longest Gly-every-third-residue run; for COL1A1 it reproduces UniProt exactly. For
   COL1A2 the run starts at the same GPM motif (91) and is 339 triplets because a GGG follows the helix end; it is capped at 338
   (91–1104). Verify against the literature before relying on α2(I) C-terminal positions.
2. **ClinVar condition labels are weak severity labels.** `PhenotypeList` is usually the condition the submitting lab chose for the
   gene, not the patient's phenotype (top values: "not provided", "Osteogenesis imperfecta type I", OI type I + classic EDS).
   `condition_tags_weak` maps text to II_perinatal_lethal / III_severe / IV_moderate ("normal sclerae, dominant form") / I_mild /
   EDS. Treat it as noisy; prefer `clinical_significance` + `review_status` for pathogenic-vs-not analyses.
3. **LOVD (the OI Variant Database) is not included.** Its site blocks scripted access and states that bulk data is available only by
   commercial licence or by contacting them as a non-commercial research entity. Do not scrape it. The owner may request access.
4. **Severity ground truth** at patient level (e.g. the 2007 OI consortium mutation compilation, Marini et al., Hum Mutat) is in
   papers, not here.

## Suggested plan
1. Baselines first: logistic / ordinal models of pathogenic (or lethal-tag) vs gnomAD-observed using chain, helix_pos (and
   distance to helix ends), substituting residue class. Report AUROC with CIs and grouped CV (group by position, so the same
   residue position is never in both train and test).
2. Periodicity features: on windows of the helix sequence around each Gly (wild type vs mutant), compute the Ramanujan
   periodicity energy at period 3 and nearby periods (Ramanujan filter bank / nested periodic subspaces). Encode residues
   numerically in several ways (one-hot, hydrophobicity, imino-acid indicator) and check robustness to encoding.
3. Test whether the features add over the baselines (likelihood ratio / ΔAUROC with grouped CV). A null result is a result.
4. Optional: the fibril D-period angle — the molecule spans about 4.5 D-periods (≈300 nm vs 67 nm), giving gap and overlap
   zones; map helix positions to D-period phase (mod D) and test association with lethality.

## Licences and citation
- ClinVar: NCBI public data; cite Landrum et al. and the file date.
- UniProt: CC BY 4.0; cite The UniProt Consortium and accessions P02452, P08123.
- gnomAD: summary data released without restriction on use (MIT on the AWS open-data registry); cite gnomAD v4 as listed at
  https://gnomad.broadinstitute.org/publications.
