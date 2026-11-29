# Transfer card T7 — lethal positions as a point process

- **Lens (field):** spatial statistics.
- **Formal structure:** a marked point pattern on a 1-D window of 338 triplets (α2 POS sites, mark = lethal tag).
- **Where it appears:** inhomogeneous Poisson vs cluster vs regular processes; gap coefficient of variation (CV ≈ 1 Poisson,
  < 1 regular, > 1 clustered); Ripley's K/L.
- **Tool imported:** random labelling of marks among observed sites (conditions on where variants are observed at all);
  gap CV and the variance-to-mean ratio of lethal counts in 10-triplet blocks.
- **Correspondence:** lethal cluster ↔ cluster process; "regularly spaced clusters" ↔ near-lattice cluster centres.
- **Where it breaks:** the observed site set itself is clinically ascertained; lethal tags are condition lists.
- **Prediction (before testing):** α2 lethal-specific marks are clustered (gap CV > 1.2, block dispersion index > 1.5,
  random-labelling p < 0.05) but cluster centres are not regular (H3 null).
- **Test:** E5 — random labelling (10,000) among α2 POS sites, all blocks (as H3).
- **Null:** random labelling.
- **Confounds:** POS site density varies along the chain (conditioning on sites handles this).
- **Scores:** novelty 2 · testability 4 · information value 3 · cost 0.5 h.
- **Lane:** exploratory (complements H3).
- **Outcome:** ledger E5.
