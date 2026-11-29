# Transfer card T3 — mutational opportunity and selection on GGN codons

- **Lens (field):** population genetics.
- **Formal structure:** counts of alleles at sites under strong purifying selection; observed counts ≈ mutation rate ×
  (1/selection coefficient) under mutation–selection balance; mutation rates differ by substitution class (transitions,
  CpG context).
- **Where it appears:** mutation–selection balance (q ≈ μ/s for dominant deleterious alleles); constraint metrics in
  gnomAD (Karczewski et al. 2020 Nature 581:434, doi:10.1038/s41586-020-2308-7).
- **Tool imported:** the ratio POS:POP per substituting residue cancels mutation rate to first order (both de novo disease
  cases and population carriers scale with μ), leaving penetrance/selection; allele-count distribution within POP as a
  selection read-out.
- **Correspondence:** substituting residue ↔ allele class; ac_total ↔ allele frequency; singleton fraction ↔ strength of
  selection.
- **Where it breaks:** ClinVar POS is ascertained clinically, not sampled; codon third base (and so CpG context) is not in
  the pack; gnomAD includes carriers of mild OI.
- **Prediction (before testing):** within POP (POP-only ∪ overlap), units whose substituting residue is small (Ala, Ser)
  have AC ≥ 2 more often than units with charged/branched/bulky residues (Asp, Glu, Arg, Val, Cys, Trp): difference in
  proportion ≥ +0.10. (Residue × class counts were inspected in P0, so the residue-level POS:POP ratios are *not* a blind
  test and are reported descriptively only.)
- **Test:** E4 — Fisher exact test of AC ≥ 2 by residue group among dev POP units; holdout once.
- **Null:** difference ≤ 0.
- **Confounds:** transitions (CpG) raise AC regardless of selection — report ts-stratified.
- **Scores:** novelty 2 (Persikov et al. 2004 Hum Mutat "stability related bias in residues replacing glycines";
  UK Biobank reduced-penetrance study) · testability 4 · information value 3 · cost 0.5 h.
- **Lane:** exploratory.
- **Outcome:** ledger E4.
