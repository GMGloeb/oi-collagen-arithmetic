# Transfer card T2 — C→N zipper folding vs regional model

- **Lens (field):** polymer physics / protein folding.
- **Formal structure:** a one-dimensional chain that assembles by a directional front (nucleation at the C-terminus,
  propagation toward the N-terminus); a point defect delays the front for everything N-terminal to it.
- **Where it appears:** zipper models of cooperative helix formation; for collagen the C-terminal propeptide nucleates
  triple-helix folding, which propagates C→N (the "gradient model" of OI severity discussed in Marini et al. 2007,
  doi:10.1002/humu.20429, which reports that lethality is *unrelated* to folding or stability domains).
- **Tool imported:** monotone dose–response in distance from the nucleation end; comparison of a monotone (linear) model
  with a regional (block-indicator) model by cross-validated log-loss.
- **Correspondence:** front position ↔ helix position; defect ↔ Gly substitution; delay ↔ over-modification time.
- **Where it breaks:** the POS/POP contrast is not severity; pathogenicity labels are partly position-agnostic (ACMG PM1).
- **Prediction (before testing):** among POS-only vs POP-only, P(POS) rises with helix position in α1 (POP enriched toward
  the N-terminus), OR per 500 residues ≈ 1.5–2.5. Within α1 POS, lethal-specific fraction rises with position (gradient),
  but a regional model (B3 indicators) fits lethal tags better than a linear gradient (Δ log-loss > 0 in favour of regions).
- **Test:** E3 in the ledger — logistic regression with chain-specific linear position (B0 + position) on dev; lethal-tag
  logistic on α1 POS (dev), linear vs B3 regions, block CV log-loss.
- **Null / falsifier:** slope CI including 0; or linear model beating regional.
- **Confounds:** substituting residue (adjusted), submitter condition lists (lethal tags noisy).
- **Scores:** novelty 1 (gradient vs regional debated since the 1990s; Marini 2007; Bodian 2008 doi:10.1021/bi800026k uses
  distance from the N-terminus) · testability 4 · information value 2 · cost 0.5 h.
- **Lane:** exploratory.
- **Outcome:** ledger E3.
