# Literature checks (2026-11-29)

Every bibliographic record below was resolved through the Crossref API (api.crossref.org/works/<DOI>) during this
session; constants were read from the sources named, not recalled. Items that could not be opened are marked UNVERIFIED
and are kept out of confirmatory analyses.

## Constants used in the analysis

| Quantity | Value used | Source actually read | Status |
|---|---|---|---|
| Kyte–Doolittle hydropathy (20 aa) | `common.KD` | IMGT Aide-mémoire table (imgt.org/IMGTeducation/Aide-memoire/_UK/aminoacids/abbreviation.html), citing Kyte & Doolittle 1982 J Mol Biol 157:105–132, doi:10.1016/0022-2836(82)90515-0; identical to Biopython `Bio.SeqUtils.ProtParamData.kd` | verified (2 sources agree) |
| Residue volume (Å³, 20 aa) | `common.VOL` | IMGT table above and thegpm.org/BIOML/aainfo/volume.htm, both citing Zamyatnin 1972 Prog Biophys Mol Biol 24:107–123, doi:10.1016/0079-6107(72)90005-3 | verified (2 sources agree) |
| D-period ≈ 234 residues; helix ≈ 4.4 D | p = 234 | PMC4423709 (234-residue staggering, ~4.4 D per triple helix); PMC3817987 (Hulmes et al. found maximal ionic + hydrophobic interaction at an offset of 234 ± 1 residues) | verified |
| D-period 232.3 ± 0.5 residues | sensitivity p = 232.3 | protocol-supplied; source not opened in this session | UNVERIFIED (sensitivity analysis only) |
| 0.4 D overlap / 0.6 D gap | not used | — | not used (no gap/overlap indicator) |
| α1(I) regions 1–200 (nonlethal), 691–823 and 910–964 (exclusively lethal); α2(I) mostly nonlethal (80%), eight regularly spaced lethal clusters; 832 mutations / 682 Gly substitutions | B3 indicators; PC3; H3 context | Marini et al. 2007 Hum Mutat 28:209–221, doi:10.1002/humu.20429 — abstract read via NCBI E-utilities (PMC4144349; full text not downloadable) | verified (abstract) |
| α2(I) cluster coordinates | not used | figure in Marini 2007 (full text not accessible) | UNVERIFIED, not used |
| Helical numbering: helical = protein − 178 (α1), − 90 (α2) | `helix_pos` convention check | Sałacińska et al. 2021 Front Genet 12:692978, doi:10.3389/fgene.2021.692978, Table 2 (COL1A1 p.Gly995Ala = p.Gly817Ala; COL1A2 p.Gly556Val = p.Gly466Val); OMIM 120160 (position 1 = first Gly of the triple helix) | verified |
| α2(I) helix 91–1104 | derived boundary | N-terminus consistent with the −90 offset above; UniProt P08123 chain 80–1119 leaves 11 N- and 15 C-telopeptide residues; the C-terminal end (1104) is not independently confirmed beyond "338 triplets" | partly verified |
| UniProt functional sites (α1 collagenase 775–776; cell-attachment motifs 567–569, 915–917; hydroxylysines 87, 930; α2 Hyl 87) | E2 features | `raw/uniprot_P02452.json`, `raw/uniprot_P08123.json` (in the pack) | from pack |

## References (DOIs resolved)
- Vaidyanathan PP 2014. Ramanujan sums in the context of signal processing — Part I. IEEE TSP 62(16):4145–4157. doi:10.1109/TSP.2014.2331617
- Vaidyanathan PP 2014. Part II: FIR representations and applications. IEEE TSP 62(16):4158–4172. doi:10.1109/TSP.2014.2331624
- Vaidyanathan PP, Tenneti S 2020. Srinivasa Ramanujan and signal-processing problems. Phil Trans R Soc A 378:20180446. doi:10.1098/rsta.2018.0446
- Tenneti & Vaidyanathan 2019 IEEE TSP 67(2) (cited in the protocol) — not resolved in this session: UNVERIFIED, not cited.
- Marini JC et al. 2007. Hum Mutat 28:209–221. doi:10.1002/humu.20429
- Richards S et al. 2015. ACMG/AMP standards. Genet Med 17:405–424. doi:10.1038/gim.2015.30
- Hulmes DJS et al. 1973. Analysis of the primary structure of collagen for the origins of molecular packing. J Mol Biol 79:137–148. doi:10.1016/0022-2836(73)90275-1
- Hulmes DJS, Miller A 1979. Quasi-hexagonal molecular packing in collagen fibrils. Nature 282:878–880. doi:10.1038/282878a0
- Orgel JPRO et al. 2006. Microfibrillar structure of type I collagen in situ. PNAS 103:9001–9005. doi:10.1073/pnas.0502718103
- Sweeney SM et al. 2008. Candidate cell and matrix interaction domains on the collagen fibril. J Biol Chem 283:21187–21197. doi:10.1074/jbc.M709319200
- Persikov AV, Ramshaw JAM, Brodsky B 2000. Amino acid propensities for the collagen triple-helix. Biochemistry 39:14960–14967. doi:10.1021/bi001560d
- Persikov AV et al. 2004. Stability related bias in residues replacing glycines within the collagen triple helix. Hum Mutat 24:330–337. doi:10.1002/humu.20091
- Bodian DL et al. 2008. Predicting the clinical lethality of OI from collagen glycine mutations. Biochemistry 47:5424–5432. doi:10.1021/bi800026k
- Bodian DL et al. 2009. Mutation and polymorphism spectrum in OI type II. Hum Mol Genet 18:463–471. doi:10.1093/hmg/ddn374
- Xiao J et al. 2015. Local amino acid sequence patterns dominate the heterogeneous phenotype for OI resulting from Gly mutations. J Struct Biol 192:127–137. doi:10.1016/j.jsb.2015.05.002
- Sałacińska K et al. 2021. Front Genet 12:692978. doi:10.3389/fgene.2021.692978
- Makeev VJu, Tumanyan VG, Esipova NG 1995. The third nucleotide of the Gly coding triplet remembers the periodicity of the collagen chain. FEBS Lett 366:33–36. doi:10.1016/0014-5793(95)00490-z
- Pattini L, Cerutti S, Mainardi L 2007. Application of the Ramanujan Fourier transform for the analysis of secondary structure content in amino acid sequences. Methods Inf Med 46:126–129. doi:10.1055/s-0038-1625380
- Karczewski KJ et al. 2020. The mutational constraint spectrum quantified from variation in 141,456 humans. Nature 581:434–443. doi:10.1038/s41586-020-2308-7
- Pagnamenta AT et al. 2025 (preprint). Reduced penetrance of COL1A1/2 pathogenic variants linked with osteogenesis imperfecta in a large population cohort. medRxiv doi:10.1101/2025.10.22.25338523
- Kyte J, Doolittle RF 1982. J Mol Biol 157:105–132. doi:10.1016/0022-2836(82)90515-0
- Zamyatnin AA 1972. Prog Biophys Mol Biol 24:107–123. doi:10.1016/0079-6107(72)90005-3

## Data citations
- ClinVar: Landrum MJ et al. 2018. Nucleic Acids Res 46:D1062–D1067. doi:10.1093/nar/gkx1153. `variant_summary.txt.gz` dated 23 Nov 2026.
- UniProt: The UniProt Consortium 2025. Nucleic Acids Res 53:D609–D617. doi:10.1093/nar/gkae1010. Accessions P02452 (seq v6), P08123 (seq v7). CC BY 4.0.
- gnomAD v4 (GraphQL API pull, 28–29 Nov 2026): cite as listed at https://gnomad.broadinstitute.org/publications.

## Statements checked after the red-team review (2026-11-29)

| Statement used | Source read | Status |
|---|---|---|
| ACMG/AMP PM1 = "located in a mutational hot spot and/or critical and well-established functional domain ... without benign variation"; PM2 = "absent from controls (or at extremely low frequency if recessive)" in population databases | Richards et al. 2015, Table 3 (author manuscript PMC4544753, table page) | verified |
| A computational model predicted lethality of α1(I) glycine substitutions with about 90% accuracy | Bodian et al. 2009, Hum Mol Genet 18:463–471, abstract (PMC2638801) | verified (attributed to the 2009 paper, not the 2008 one) |
| Lethal α2(I) clusters are "concentrated in two-thirds of the chain" | Sałacińska et al. 2021, Introduction (full text read, CC BY), summarising Marini et al. 2007 | verified as a secondary statement |
| HGVS variant nomenclature | den Dunnen et al. 2016, Hum Mutat 37:564–569, doi:10.1002/humu.22981 | DOI resolved |
| Presence in population databases does not establish benignity | Gudmundsson et al. 2022, Hum Mutat 43:1012–1030, doi:10.1002/humu.24309 | DOI resolved |
| Reduced penetrance of COL1A1/2 P/LP variants in UK Biobank | Pagnamenta, Fasham, Beaumont et al. 2025, medRxiv, doi:10.1101/2025.10.22.25338523 (preprint; UK Biobank summary page read) | verified (preprint) |
| Human Mutation author guidelines: numbered square-bracket references in order of first citation; abstract self-contained, citation-free, at most 300 words; data availability statement required; null/negative results considered | onlinelibrary.wiley.com/page/journal/humu/homepage/author-guidelines (read through search-engine extracts; the page itself refused direct fetching) | partly verified |
| Wiley policy: use of generative AI must be described in Methods or Acknowledgements; AI tools cannot be authors | Wiley generative-AI guidance as restated in a Wiley journal policy PDF (onlinelibrary.wiley.com) | verified (secondary) |
