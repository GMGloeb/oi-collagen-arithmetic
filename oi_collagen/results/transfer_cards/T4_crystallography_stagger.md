# Transfer card T4 — axial stagger as a 1-D cut-and-project packing

- **Lens (field):** crystallography / quasicrystals.
- **Formal structure:** points x (helix positions) mapped to the circle R/pZ; molecules of length L = 1014 ≈ 4.33 p
  overlap so that residues x, x ± p, x ± 2p occupy the same axial slab of the fibril (Hodge–Petruska stagger; quasi-hexagonal
  lateral packing, Hulmes & Miller 1979 Nature 282:878, doi:10.1038/282878a0).
- **Tool imported:** "lateral neighbours share D-phase": a site's fibril environment is shared with sites ±234 residues
  (±78 triplets) away on the same chain type.
- **Correspondence:** D-phase ↔ perpendicular-space coordinate; D-period ↔ lattice constant; overlap/gap ↔ acceptance window.
- **Where it breaks:** the 3-D microfibril twist (Orgel et al. 2006 PNAS 103:9001, doi:10.1073/pnas.0502718103) means
  axial co-location is not lateral contact for all pairs; the residue→zone mapping needs telopeptide lengths and a
  structural model we do not take as verified here, so no gap/overlap indicator is used.
- **Prediction (before testing):** weak or no lateral-neighbour coherence: the correlation between smoothed POS-vs-POP
  log-odds at triplet t and t + 78 (same chain) is |r| < 0.2 and not above a circular-shift null (p > 0.05).
- **Test:** E6 — Pearson r of the Gaussian-smoothed (σ = 5 triplets) dev log-odds at lag 78 vs 2,000 circular shifts of
  one copy; also H2 (confirmatory) for the direct phase effect.
- **Null:** circular-shift distribution.
- **Confounds:** large-scale position trend (detrend by B1 spline residuals).
- **Scores:** novelty 3 (closest: Sweeney et al. 2008 J Biol Chem fibril interaction-domain maps; San Antonio lab
  "interactome" maps) · testability 3 · information value 3 · cost 1 h.
- **Lane:** exploratory (E6) + confirmatory (H2).
- **Outcome:** ledger E6, H2.
