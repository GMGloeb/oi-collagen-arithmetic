# Transfer card T5 — Gly-X-Y as a constrained code; local redundancy as a buffer

- **Lens (field):** information and coding theory.
- **Formal structure:** a constrained sequence (every third symbol fixed) whose free symbols (X, Y) vary in entropy along
  the chain; a "symbol error" at a fixed position.
- **Where it appears:** constrained codes and error tolerance; in collagen, imino-rich (Pro/Hyp) stretches are the most
  stable (Persikov, Ramshaw & Brodsky 2000 Biochemistry 39:14960, doi:10.1021/bi001560d, host–guest propensities).
- **Tool imported:** Shannon entropy of the X/Y alphabet in a window; imino (Pro) density as redundancy.
- **Correspondence:** low entropy + high Pro ↔ highly redundant, stable code; Gly substitution ↔ symbol error.
- **Where it breaks:** "buffering" here is thermodynamic, not combinatorial; B2 already has the local Pro indicators.
- **Prediction (before testing):** POP sites sit in windows (12 triplets) with higher Pro density and lower X/Y entropy;
  adding entropy and Pro density to B2 raises dev ΔAUROC by +0.005 to +0.02 (small, CI may include 0).
- **Test:** E1 — B2 + {entropy_w36, pro_density_w36} vs B2, same CV/bootstrap machinery; holdout once.
- **Null:** ΔAUROC CI including 0.
- **Confounds:** position; B2's Pro indicators (overlap by design).
- **Scores:** novelty 2 (Xiao et al. 2015, PMC4898063, local sequence patterns; Bodian 2008) · testability 5 ·
  information value 3 · cost 0.5 h.
- **Lane:** exploratory.
- **Outcome:** ledger E1.
