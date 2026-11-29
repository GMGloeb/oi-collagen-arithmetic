# Interdisciplinary research protocol — math-medicine data pack

Version 1.0 · 28 Nov 2026 · Folder owner: GMGloeb
Applies to both projects in this folder. Each project also has its own `PROTOCOL.md`.

## 0. Read order

1. This file: rules and method shared by both projects.
2. `README.md`: what is in the pack.
3. `<project>/AGENT_BRIEF.md`: data dictionary and caveats.
4. `<project>/PROTOCOL.md`: questions, analysis plan, deliverables.

Work on one project per session unless the owner says otherwise.

## 1. Mission

Use breadth across fields to find structure that a single-field research group would probably miss, and test it honestly
with the data in this folder.

A session succeeds if it produces either:
- **a finding** that survives its pre-registered test and a red-team pass, with a clear account of which field's idea made it
  possible; or
- **a documented negative result** that rules an idea out and explains why.

Both count. An "interesting connection" with no test does not.

## 2. Ground rules (fixed)

**Data**
- Use only the data in this folder, including files fetched by `mri_sampling/fetch_large_files.sh` (checksums in
  `mri_sampling/mri_manifest.tsv`). Do not bring in new datasets.
- Do not scrape LOVD or any site whose terms forbid scripted access. Do not sign data agreements or accept terms of service on
  the owner's behalf (fastMRI, mridata.org).
- Literature is allowed: read papers to learn methods, take published constants or tables, and check novelty. Every number
  taken from the literature must be read from the source, not recalled, and cited with a DOI or URL. If you cannot open the
  source, mark the value UNVERIFIED and keep it out of confirmatory analyses. References in these protocols marked "(verify)"
  were written from memory; check them before citing.
- Treat files under `raw/` and `data/` as read-only. Write all outputs under `<project>/results/`.
- Never delete files; deletion may be switched off in this folder. To replace a file, write a new version (`_v2`).

**Integrity**
- No fabricated results, citations or quotations. If a run fails, report the failure.
- Keep confirmatory and exploratory work separate (§4) and label every claim with its lane.
- Report effect sizes with uncertainty, not only p-values. Log every test you run in the idea ledger, including the failures.
- Label every mathematical statement as one of:
  - **Theorem**: published and cited
  - **Proposition**: proved in an appendix, or verified by exhaustive computation over a stated range
  - **Conjecture**
  - **Observation**: an empirical pattern

**Scope**
- Research only, not medical advice. Make no statement about what any individual patient or variant means clinically, and no
  recommendation for clinical decisions or for scanning patients.

**Reproducibility**
- One command must rebuild every table and figure from the raw data (`python run_all.py` or `make all`). Fix random seeds.
  Record the Python and package versions in `results/environment.txt`.
- Default stack: Python 3 with numpy, scipy, pandas, scikit-learn, statsmodels and matplotlib. For MRI, also h5py, ismrmrd,
  and sigpy or finufft; BART is optional. Install into a virtual environment with pip, and never use sudo.

## 3. The cross-field method

1. **Formalize neutrally.** Restate the problem in mathematics with no domain words: the objects, their symmetries and
   invariants, and what is known exactly versus measured noisily. Example: "a length-1014 categorical sequence with an exact
   period-3 constraint and labelled point defects."
2. **Sweep the lenses.** Go through the project's lens list (at least 6 fields; add your own) and write a transfer card for
   each (`templates/transfer_card.md`). A card answers:
   - where this formal structure already appears in that field, and which tool or theorem handles it there;
   - the explicit correspondence between the two settings, and where it breaks;
   - a falsifiable prediction, including direction and rough size;
   - the test you can run with the data here, the null model, and the cost.
3. **Triage.** Score each card 1–5 on four things: novelty (after a quick literature check), testability with the data here,
   information value (would either outcome change what we believe?), and cost. Take the top 3–5 forward, cheapest decisive
   tests first.
4. **Predict, then test.** Write the prediction into the ledger before running anything. Then run it and record the result.
5. **Look for convergence.** If two independent lenses predict the same thing and both hold up, flag the result "convergent";
   it is stronger evidence. Record contradictions between lenses too; they are informative.
6. **Red-team.** Before reporting any positive finding, try to break it. Check for:
   - leakage between training and test data;
   - confounds (position, residue identity, mutational opportunity, label provenance, trajectory convention);
   - multiple comparisons, and simpler explanations;
   - sensitivity to arbitrary choices such as window sizes, encodings and seeds.
   If you can start a sub-agent, give this step to one that has not seen your reasoning.
7. **Audit novelty.** Search the literature before calling anything new. Cite the closest prior work and say exactly what is new.
8. **Write the bridge.** Explain each result in the language of every field it touches, with a glossary table, so a specialist
   on either side can judge it.

**No analogy theater.** A cross-field idea counts only if it leads to a computation whose result could have come out the
other way.

## 4. Two lanes and a holdout

- **Confirmatory lane:** the primary hypotheses in the project protocol.
  - Fill in `templates/prereg_template.md` as `results/prereg.md` and freeze it before looking at outcome data for those
    hypotheses. Record its SHA-256 and a UTC timestamp in `results/research_log.md`.
  - Later changes go in an append-only amendments section that gives the reason. The original text stays.
- **Exploratory lane:** free, but everything you try goes into `results/idea_ledger.csv`. An exploratory positive is
  hypothesis-generating until it is confirmed on the holdout.
- **Holdout:** each project protocol defines a holdout split. Create it in Phase 0 with the fixed seed, and do not look at it
  until confirmation. Test each exploratory finding on the holdout once only, and record the outcome either way.
- **Multiple comparisons:** use the project protocol's correction in the confirmatory lane. In the exploratory lane, report
  the ledger count (how many things you tried) next to any result.

## 5. Phases and checkpoints

| Phase | Work | Checkpoint |
|---|---|---|
| P0 | Verify checksums, load the data, reproduce the counts in the brief, create the holdout, write the data audit | CP0 |
| P1 | Positive controls: the method must recover known structure before you trust it | CP1 |
| P2 | Lens sweep, triage, freeze the pre-registration | CP2 |
| P3 | Confirmatory analysis | CP3 |
| P4 | Exploratory lane (no more than 40% of the time budget), then holdout confirmation | CP4 |
| P5 | Red team, novelty audit, report | final |

- At each checkpoint, add a dated entry to `results/research_log.md`: what was done, decisions, deviations, next step.
- If the owner is reachable, send a five-line summary at CP1, CP2 and CP3. Wait for an answer only before a step that cannot be
  undone or is expensive; otherwise carry on.
- **Stop** and report if:
  - the data audit does not reproduce the brief's counts;
  - a positive control fails and cannot be fixed (skip P3; report the failure);
  - the time budget runs out (write the report with what exists).
- **Default budget:** about one working day of agent time per project, on laptop-scale compute (no GPU needed).

## 6. Deliverables (per project, under `<project>/results/`)

- `REPORT.md`
  - Opens with a one-page summary: the question, the answer, the confidence, and what is new versus already known.
  - Then: methods; results (confirmatory first, then exploratory); negative results; limitations; red-team findings; novelty
    audit with the closest prior work; the bridge glossary.
  - Ends with next steps, including which data would change the conclusion (for example, LOVD severity data or fastMRI).
- `prereg.md` (frozen) with its amendments.
- `idea_ledger.csv`, using the columns in `templates/idea_ledger.csv`.
- `transfer_cards/`, one Markdown file per card.
- `figures/`, `tables/`, `code/` (including `run_all.py`), `environment.txt`, `research_log.md`.

## 7. Cross-project note

The two projects share their arithmetic.
- #3 uses Ramanujan sums and Farey dictionaries to detect integer periods.
- #1 uses continued fractions and the three-gap theorem to describe how rotations fill a circle.

Both rest on the same rational structure, with Farey fractions appearing in each. An agent on either project should check
whether a tool from the other applies and record it as a transfer card. Two examples: the ratio of the collagen helix
length to the D-period as a Diophantine question in #3; Ramanujan-subspace analysis of spoke-order sequences in #1.
