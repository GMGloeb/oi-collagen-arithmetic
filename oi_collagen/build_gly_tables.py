"""Build tidy glycine-substitution tables for COL1A1/COL1A2 from ClinVar, UniProt and gnomAD.

Usage: python3 -I build_gly_tables.py <data_dir> <out_dir>
"""
import csv, json, os, re, sys
from collections import Counter

data, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
csv.field_size_limit(10**8)

AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
       "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}
GENES = {"COL1A1": ("P02452", "NM_000088"), "COL1A2": ("P08123", "NM_000089")}

def seq(acc):
    return json.load(open(os.path.join(data, f"uniprot_{acc}.json")))["sequence"]["value"]

def helix(s):
    """Longest run of consecutive triplets whose first residue is Gly (Gly-X-Y), as 1-based (start, end)."""
    best = (0, 0, 0)
    for r in range(3):
        i = r; run_start = None
        while i < len(s):
            if s[i] == "G":
                if run_start is None: run_start = i
                n = (i - run_start) // 3 + 1
                if n > best[0]: best = (n, run_start, i + 2)
            else:
                run_start = None
            i += 3
    n, a, b = best
    raw = n
    if n > 338:  # both collagen I chains have 338 Gly-X-Y triplets; a Gly-led triplet just past the helix end extends the raw run
        n = 338; b = a + 3 * n - 1
    return a + 1, b + 1, n, raw

def severity(pheno):
    p = pheno.lower(); tags = []
    if re.search(r"type (ii|2)\b", p) or "perinatal lethal" in p or "lethal" in p: tags.append("II_perinatal_lethal")
    if re.search(r"type (iii|3)\b", p) or "progressively deforming" in p: tags.append("III_severe")
    if re.search(r"type (iv|4)\b", p) or "normal sclerae" in p: tags.append("IV_moderate")
    if re.search(r"type (i|1)\b", p): tags.append("I_mild")
    if "ehlers" in p: tags.append("EDS")
    if "osteogenesis imperfecta" in p and not tags: tags.append("OI_unspecified")
    return ";".join(tags)

info = {}
for g, (acc, nm) in GENES.items():
    s = seq(acc); a, b, n, raw = helix(s)
    info[g] = {"uniprot": acc, "refseq_prefix": nm, "length": len(s), "helix_start": a, "helix_end": b, "helix_triplets": n,
               "raw_gly_x_y_run_triplets": raw}

# ClinVar: GRCh38 rows, single-nucleotide Gly substitutions on the canonical transcript.
rows = []; checks = Counter()
pat = re.compile(r"^(NM_\d+\.\d+)\((COL1A[12])\):(c\.[^ ]+) \(p\.Gly(\d+)([A-Z][a-z]{2})\)$")
with open(os.path.join(data, "clinvar_OI_genes.variant_summary.tsv"), encoding="utf-8") as f:
    r = csv.DictReader(f, delimiter="\t")
    for x in r:
        if x["Assembly"] != "GRCh38" or x["GeneSymbol"] not in GENES or x["Type"] != "single nucleotide variant": continue
        m = pat.match(x["Name"])
        if not m: continue
        tx, g, c, pos, alt = m.group(1), m.group(2), m.group(3), int(m.group(4)), m.group(5)
        if not tx.startswith(GENES[g][1]) or alt not in AA3 or alt == "Gly": continue
        s = seq(GENES[g][0]); ok = 0 < pos <= len(s) and s[pos - 1] == "G"
        checks["ref_is_gly" if ok else "ref_mismatch"] += 1
        h = info[g]; inh = h["helix_start"] <= pos <= h["helix_end"]
        hp = pos - h["helix_start"] + 1 if inh else ""
        rows.append({"gene": g, "transcript": tx, "hgvs_c": c, "protein_pos": pos, "alt_aa": AA3[alt],
                     "variant_class": "nonsense" if alt == "Ter" else "missense",
                     "in_triple_helix": int(inh), "helix_pos": hp, "helix_triplet": (hp - 1) // 3 + 1 if inh else "",
                     "ref_matches_uniprot": int(ok), "clinical_significance": x["ClinicalSignificance"],
                     "review_status": x["ReviewStatus"], "n_submitters": x["NumberSubmitters"],
                     "phenotypes": x["PhenotypeList"], "condition_tags_weak": severity(x["PhenotypeList"]),
                     "origin": x["OriginSimple"], "last_evaluated": x["LastEvaluated"],
                     "clinvar_variation_id": x["VariationID"], "grch38_chr": x["Chromosome"], "grch38_pos": x["PositionVCF"],
                     "ref": x["ReferenceAlleleVCF"], "alt": x["AlternateAlleleVCF"]})
rows.sort(key=lambda d: (d["gene"], d["protein_pos"], d["alt_aa"]))
with open(os.path.join(out, "clinvar_gly_substitutions_COL1A1_COL1A2.tsv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)

# gnomAD v4: missense Gly substitutions on the canonical transcript.
grows = []
for g in GENES:
    d = json.load(open(os.path.join(data, f"gnomad_r4_{g}.json")))["data"]["gene"]
    for v in d["variants"]:
        hp_ = v.get("hgvsp") or ""
        m = re.fullmatch(r"p\.Gly(\d+)([A-Z][a-z]{2})", hp_)
        if not m or v.get("transcript_id") != d["canonical_transcript_id"] or m.group(2) not in AA3 or m.group(2) == "Gly": continue
        pos = int(m.group(1)); h = info[g]; inh = h["helix_start"] <= pos <= h["helix_end"]
        ex, ge = v.get("exome") or {}, v.get("genome") or {}
        ac = (ex.get("ac") or 0) + (ge.get("ac") or 0); an = (ex.get("an") or 0) + (ge.get("an") or 0)
        grows.append({"gene": g, "variant_id": v["variant_id"], "transcript": v["transcript_id"], "hgvs_c": v.get("hgvsc"),
                      "protein_pos": pos, "alt_aa": AA3[m.group(2)], "variant_class": "nonsense" if m.group(2) == "Ter" else "missense",
                      "in_triple_helix": int(inh),
                      "helix_pos": pos - h["helix_start"] + 1 if inh else "", "consequence": v.get("consequence"),
                      "ac_exome": ex.get("ac"), "an_exome": ex.get("an"), "ac_genome": ge.get("ac"), "an_genome": ge.get("an"),
                      "ac_total": ac, "an_total": an})
grows.sort(key=lambda d: (d["gene"], d["protein_pos"], d["alt_aa"]))
with open(os.path.join(out, "gnomad_v4_gly_substitutions_COL1A1_COL1A2.tsv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(grows[0]), delimiter="\t"); w.writeheader(); w.writerows(grows)

# Helix coordinates and per-residue sequence tables.
json.dump(info, open(os.path.join(out, "collagen_I_helix_coordinates.json"), "w"), indent=1)
for g, h in info.items():
    s = seq(h["uniprot"])
    with open(os.path.join(out, f"{g}_residues.tsv"), "w", encoding="utf-8") as f:
        f.write("protein_pos\taa\tin_triple_helix\thelix_pos\ttriplet_phase\n")
        for i, a in enumerate(s, 1):
            inh = h["helix_start"] <= i <= h["helix_end"]; hp = i - h["helix_start"] + 1 if inh else ""
            f.write(f"{i}\t{a}\t{int(inh)}\t{hp}\t{(hp - 1) % 3 if inh else ''}\n")

summary = {"helix": info, "clinvar_rows": len(rows), "clinvar_ref_checks": dict(checks),
           "clinvar_in_helix": sum(r["in_triple_helix"] for r in rows),
           "clinvar_by_gene": dict(Counter(r["gene"] for r in rows)),
           "clinvar_condition_tags_weak": dict(Counter(t for r in rows for t in (r["condition_tags_weak"].split(";") if r["condition_tags_weak"] else ["none"]))),
           "clinvar_significance": dict(Counter(r["clinical_significance"] for r in rows).most_common(8)),
           "clinvar_variant_class": dict(Counter(r["variant_class"] for r in rows)),
           "clinvar_missense_in_helix": sum(r["in_triple_helix"] and r["variant_class"] == "missense" for r in rows),
           "gnomad_variant_class": dict(Counter(r["variant_class"] for r in grows)),
           "gnomad_missense_in_helix": sum(r["in_triple_helix"] and r["variant_class"] == "missense" for r in grows),
           "gnomad_rows": len(grows), "gnomad_in_helix": sum(r["in_triple_helix"] for r in grows)}
json.dump(summary, open(os.path.join(out, "build_summary.json"), "w"), indent=1)
print(json.dumps(summary, indent=1))
