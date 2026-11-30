# Arithmetic periodicity of the collagen I helix and glycine-substitution pathogenicity

A pre-registered test of whether number-theoretic structure in the collagen I triple helix (Ramanujan-subspace
periodicity of the local sequence, and position within the 234-residue D-period of the fibril) helps separate
helix glycine substitutions reported as pathogenic in ClinVar from those carried in gnomAD v4.

**Research only. Nothing in this repository is medical advice or a statement about what any variant means for any person.**

## Result in brief

| Question | Answer |
|---|---|
| H1: do Ramanujan-subspace features of the local sequence add to chain, position, residue and local context? | No. ΔAUROC +0.008 (95% CI −0.039 to +0.045); holdout −0.047 |
| H2: does the D-period phase of a site add? | No. ΔAUROC +0.019 (−0.017 to +0.057), Holm p 0.62; arbitrary periods give gains as large or larger |
| H3: are α2(I) lethal-tagged positions periodically spaced? | No (p = 0.998 under both nulls), although the test recovers planted periodic patterns |
| What does carry signal? | Chain and substituting residue alone: cross-validated AUROC 0.73. Position and local context add nothing or hurt |
| Method note | Permuted, label-free copies of the features move AUROC by up to 0.04 and 8 of 20 of their bootstrap intervals exclude 0, so prediction-level bootstrap intervals are too narrow for feature-addition comparisons of this size. The baseline deficit of local context is mainly an artefact of log-loss penalty tuning (red team) |

Full write-up: [`oi_collagen/results/REPORT.md`](oi_collagen/results/REPORT.md). Manuscript (Human Mutation format):
[`paper/`](paper/).

## Layout

```
README.md                  this file
PROTOCOL.md                shared research protocol (rules, cross-field method, phases)
DATA_PACK_README.md        description of the original data pack (both projects; only project #3 is here)
MANIFEST.sha256            checksums of the original data pack (the oi_collagen/ entries are verified by the pipeline)
templates/                 pre-registration, transfer-card and ledger templates
requirements.txt           Python packages (versions used)
LICENSE                    MIT licence (code)
LICENSE-CC-BY-4.0.txt      CC BY 4.0 licence (text, tables, figures, manuscript)
oi_collagen/
  AGENT_BRIEF.md           data dictionary and caveats
  PROTOCOL.md              study protocol for project #3
  build_gly_tables.py      builds derived/ from raw/
  raw/                     ClinVar, UniProt and gnomAD downloads (read-only)
  derived/                 glycine-substitution tables built from raw/
  results/
    REPORT.md              full report, generated from the tables by code/make_report.py
    prereg.md              pre-registration (frozen text + append-only amendments)
    prereg_frozen_2026-11-29T0417Z.md   the plan exactly as frozen (SHA-256 111a472e…62ac3)
    pc_spec.md             positive-control specification (with amendment A1)
    research_log.md        dated log of every checkpoint, decision and deviation
    idea_ledger.csv        every test run, with the prediction written before it ran
    literature_checks.md   sources for every constant and reference (DOIs resolved via Crossref)
    transfer_cards/        eight cross-field idea cards (T1–T8)
    red_team/              independent red-team review (RED_TEAM.md) and its own re-analysis code
    verification/          clean-rebuild comparison, rebuild log, number audits of the report and manuscript
    code/                  analysis code; run_all.py rebuilds everything
    tables/                all numeric outputs (JSON/TSV)
    figures/               figures used in the report and paper
    environment.txt        Python and package versions of the last full run
paper/
  manuscript_human_mutation.docx   manuscript (Human Mutation format)
  manuscript_human_mutation.pdf    PDF rendering of the same file
  build/                           scripts that generate the manuscript from the result tables
```

## Reproduce

Python 3.10 or later.

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
cd oi_collagen && python3 results/code/run_all.py      # about 53 minutes on 2 CPU cores (measured)
python3 results/code/make_report.py                     # regenerates REPORT.md from the tables
```

`run_all.py` checks the raw-file checksums, rebuilds `derived/` and compares it byte for byte, then runs the positive
controls, the confirmatory analysis (H1–H3), the exploratory lane, the added checks and the figures. All seeds are fixed;
a rebuild in a fresh directory reproduced every reported value.

To regenerate the manuscript from the tables (Node.js; `npm install` in `paper/build` fetches the `docx` package):

```bash
cd paper/build && npm install && python3 make_values.py ../../oi_collagen/results && node build.js ../../oi_collagen/results ../manuscript_human_mutation.docx
```

## Data sources and citation

- ClinVar `variant_summary.txt.gz` dated 23 Nov 2026, filtered to 24 OI genes. Landrum et al., Nucleic Acids Res 2018,
  doi:10.1093/nar/gkx1153.
- UniProt P02452 (COL1A1) and P08123 (COL1A2). The UniProt Consortium, Nucleic Acids Res 2025, doi:10.1093/nar/gkae1010.
  CC BY 4.0.
- gnomAD v4 variants in COL1A1 and COL1A2 (GraphQL API, 28–29 Nov 2026). Cite as listed at
  https://gnomad.broadinstitute.org/publications.

## Use of AI

The owner designed the study and wrote the protocols. The analysis code, results, report and manuscript draft were
produced by Claude (Anthropic, model Claude Opus 5.5) working under those protocols; an independent Claude sub-agent,
given only the files, re-computed the main results and reviewed the analysis (`red_team/`). The owner is responsible
for review before any submission.

## Licence

Copyright (c) 2026 Garrett M. Gloeb. Three sets of terms apply:

- **Code: MIT** ([`LICENSE`](LICENSE)). This covers the Python, JavaScript and build files:
  `oi_collagen/build_gly_tables.py`, `oi_collagen/results/code/`, the `.py` files in `oi_collagen/results/red_team/`,
  the scripts and `package.json` in `paper/build/`, and `requirements.txt`.
- **Everything else written for this project: CC BY 4.0** ([`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt)). This
  covers the manuscript, report, protocols, pre-registration, logs, ledger, transfer cards, red-team review, templates,
  tables and figures. Please cite the repository or the manuscript when you reuse them.
- **Third-party data keep their own terms.** The files in `oi_collagen/raw/` are copies of ClinVar, gnomAD and UniProt
  records (see "Data sources and citation" above; UniProt is CC BY 4.0). The tables in `oi_collagen/derived/` are built
  from them, so the source terms and citations apply to them as well.
