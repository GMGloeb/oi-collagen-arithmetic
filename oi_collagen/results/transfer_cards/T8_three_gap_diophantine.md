# Transfer card T8 — three-gap theorem and continued fractions for site phases mod D (from project #1)

- **Lens (field):** Diophantine approximation / the other project (#1 golden-angle MRI sampling).
- **Formal structure:** the phases φ_t = frac(3(t − 1)/p), t = 1…338, i.e. an orbit of rotation by α = 3/p on the circle.
- **Where it appears:** Steinhaus three-gap theorem: N points of a rotation orbit split the circle into at most three gap
  lengths determined by the continued-fraction convergents of α.
- **Tool imported:** continued fractions of α for p = 234 (α = 1/78 exactly: a 78-point lattice, phases repeat every 78
  triplets), p = 233 (α = 3/233) and p = 232.3.
- **Correspondence:** Gly sites ↔ orbit points; D-phase bins ↔ arcs; rational α ↔ periodic sampling of the phase circle.
- **Where it breaks:** biological D is not exactly a rational number of residues (232–234); 338 triplets cover the circle
  4.33 times for any p in range, so all three choices sample the phase circle almost uniformly.
- **Prediction (before testing):** the phase sets for the three p values are near-uniform (max gap ≤ 2/338 of the circle
  for p = 233 and 232.3; exactly 1/78 for 234), so H2 results are insensitive to p (|ΔAUROC difference| < 0.01).
  This is the same falsifiable consequence as T1's "13/3 coincidence" check → a convergence test.
- **Test:** compute gap structure (Proposition by exhaustive computation); H2 sensitivity S7.
- **Null:** —
- **Scores:** novelty 3 · testability 5 · information value 2 · cost 0.25 h.
- **Lane:** exploratory / sensitivity.
- **Outcome:** ledger E7, H2-S7.
