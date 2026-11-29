# Mathematical-medicine data pack (pulled 28 Nov 2026)

**Agents: start with `PROTOCOL.md`**, the shared rules and cross-field method. Then read `<project>/AGENT_BRIEF.md` (the data)
and `<project>/PROTOCOL.md` (the study plan). Templates are in `templates/`.

Two projects, each with an `AGENT_BRIEF.md` written for an agent to pick up cold.

| Folder | Project | What is here | Size here |
|---|---|---|---|
| `oi_collagen/` | #3 Ramanujan-sum periodicity vs OI glycine substitutions | ClinVar (24 OI genes), UniProt COL1A1/COL1A2, gnomAD v4 COL1A1/COL1A2, derived Gly-substitution tables, build script | ≈ 25 MB |
| `mri_sampling/` | #1 Diophantine / golden-angle radial MRI sampling | 41 open raw-k-space files from 4 Zenodo records (RAGA paper data + 3 PTB radial sets), full manifest, fetch script for 9 large files | ≈ 94 MB (+1.76 GB via script) |

`MANIFEST.sha256` lists a SHA-256 for every delivered file (`shasum -a 256 -c MANIFEST.sha256` from this folder on a Mac).

## What still needs you
1. **Large MRI files:** run `bash mri_sampling/fetch_large_files.sh` on your Mac (or let your agent). The sandbox this was built in
   could not hand over files above 25 MB, and your desktop sandbox cannot reach Zenodo. Each download is MD5-checked.
2. **fastMRI** (knee raw k-space, ≈1.35 TB): sign up and accept the data sharing agreement at https://fastmri.med.nyu.edu/.
3. **mridata.org** (Stanford fully sampled 3D FSE knees, CC BY-NC 4.0): governed by the site's Terms of Service; accept before download.
4. **LOVD OI Variant Database:** bulk access only by licence or by contacting them as a non-commercial researcher
   (https://www.lovd.nl/ → contact). A short note saying who you are, the dissertation topic, which genes (COL1A1, COL1A2), and that
   you want a research export rather than scraping is what their notice asks for.

Research only. Nothing here is medical advice.
