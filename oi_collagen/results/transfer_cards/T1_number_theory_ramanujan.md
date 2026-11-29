# Transfer card T1 — Ramanujan subspaces and the 234 | 1014 divisor lattice

- **Lens (field):** number theory / signal processing.
- **Formal structure in this problem:** a length-1014 real sequence (per chain, per residue scale) with an exact period-3
  constraint (Gly at n ≡ 0 mod 3) and labelled point sites at n ≡ 0 mod 3; a candidate second period p ≈ 232–234 with
  p ∤ 1014 except p = 234 (1014 = 2·3·13², 234 = 2·3²·13, gcd 78).
- **Where it appears in the lens field:** integer-period detection with Ramanujan sums c_q(n) and Ramanujan subspaces S_q
  (Vaidyanathan 2014, IEEE TSP 62(16):4145, doi:10.1109/TSP.2014.2331617; Vaidyanathan & Tenneti 2020, Phil Trans R Soc A
  378:20180446, doi:10.1098/rsta.2018.0446). For divisors q of the window length the S_q are orthogonal and give the
  Ramanujan Periodic Transform.
- **Tool imported:** orthogonal projection onto windowed S_q; nested periodic subspace ⊕_{d|p} S_d.
- **Correspondence:**

  | This problem | Lens field |
  |---|---|
  | residue scale along the helix | discrete-time signal x(n) |
  | Gly-X-Y repeat | hidden period 3 |
  | D-stagger 234 residues | hidden period p ≈ 234 |
  | window of 36 residues around a site | finite-duration (FIR) segment, N = 36 |

- **Where the analogy breaks:** the helix holds only 4.33 copies of the D period, so S_230…S_236 are almost collinear
  (principal cosine 0.9995, CP1); periods are not resolvable. For q | N (the primary F1 set: q = 3, 6, 9 at N = 36),
  S_q projection equals DFT-bin energy (Proposition, verified to 8e-15), so "Ramanujan" adds nothing over DFT there.
- **Prediction (before testing):** H1 null — ΔAUROC(B2+F1 vs B2) within ±0.02, CI including 0, because B2 already holds
  the Pro and charge of the 10 nearest X/Y residues, and the q = 3/6/9 shares of a 36-residue window are smooth
  functions of the same residues. If D = 234 exactly mattered, F2 results at p = 234 would differ from p = 232.3 and 233;
  predicted: they do not (|ΔAUROC difference| < 0.01).
- **Test:** H1 (confirmatory); F2 period sensitivity (H2 sensitivity S7).
- **Null / falsifier:** ΔAUROC lower 95% bound > 0 and holdout ΔAUROC > 0 would falsify the null prediction.
- **Confounds:** position (B1 spline), local residue identity (B2), substituting residue (B0).
- **Scores (1–5):** novelty 4 (closest prior work: Pattini, Cerutti & Mainardi 2007 Methods Inf Med 46:126, Ramanujan–Fourier transform on
  protein sequences; no use for collagen variant effect found) · testability 5 · information value 3 · cost 1 h.
- **Lane:** confirmatory (H1), sensitivity (p).
- **Outcome:** see ledger L-H1, L-H2-S7 and REPORT.md.
