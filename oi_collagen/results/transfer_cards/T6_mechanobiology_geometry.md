# Transfer card T6 — functional geometry: distances to annotated functional sites

- **Lens (field):** mechanobiology / materials.
- **Formal structure:** distance of each site to a small set of marked points on the line (cleavage, cell-attachment,
  cross-link residues).
- **Where it appears:** stress concentration and ligand-binding interfaces; MLBRs aligned with lethal regions (Marini 2007).
- **Tool imported:** distance-to-feature covariates. Positions taken only from the UniProt entries in the pack
  (P02452, P08123; helix numbering = protein − 178 / − 90): α1 collagenase cleavage 775–776; α1 cell-attachment motifs
  567–569 and 915–917; hydroxylysines used in cross-linking (α1 87, 930; α2 87).
- **Correspondence:** site distance ↔ distance to a load-bearing or binding interface.
- **Where it breaks:** UniProt annotations are incomplete (no integrin GFOGER, no proteoglycan sites, α2 sparse); POP vs
  POS is not severity.
- **Prediction (before testing):** POS enriched within 30 residues of any annotated α1 site; adding log-distance features to
  B2 gives ΔAUROC +0.00 to +0.02 (CI likely includes 0) and is smaller than the B3 (Marini regions) gain.
- **Test:** E2 — B2 + {log(1 + min distance to annotated site), within-30 indicator} vs B2; holdout once.
- **Null:** ΔAUROC CI including 0.
- **Confounds:** position (spline); α1-only annotations (feature is chain-specific).
- **Scores:** novelty 2 · testability 4 · information value 2 · cost 0.5 h.
- **Lane:** exploratory.
- **Outcome:** ledger E2.
