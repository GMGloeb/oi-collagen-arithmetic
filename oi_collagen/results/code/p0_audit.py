"""P0: checksums, rebuild of derived/, reproduction of the brief's counts, label audit and holdout.

Writes tables/p0_*.{json,tsv} and tables/units.tsv. Stops (non-zero exit) if a count does not reproduce.
"""
from __future__ import annotations

import csv
import filecmp
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from collections import Counter

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    out = {}
    # 1. checksums (MANIFEST lives one level above oi_collagen/)
    manifest = os.path.join(os.path.dirname(C.PROJECT), "MANIFEST.sha256")
    ok = bad = 0
    missing = []
    if os.path.exists(manifest):
        root = os.path.dirname(manifest)
        for line in open(manifest, encoding="utf-8"):
            digest, rel = line.strip().split(None, 1)
            if not rel.startswith("oi_collagen/"):
                continue
            p = os.path.join(root, rel)
            if not os.path.exists(p):
                missing.append(rel)
                continue
            if sha256(p) == digest:
                ok += 1
            else:
                bad += 1
        out["checksums_oi_collagen"] = {"ok": ok, "bad": bad, "missing": missing}
    else:
        out["checksums_oi_collagen"] = "MANIFEST.sha256 not found (run from the data pack to verify)"

    # 2. rebuild derived/ with the pack's script and compare byte-for-byte
    with tempfile.TemporaryDirectory() as td:
        subprocess.run([sys.executable, "-I", os.path.join(C.PROJECT, "build_gly_tables.py"), C.RAW, td], check=True,
                       stdout=subprocess.DEVNULL)
        same = {f: filecmp.cmp(os.path.join(C.DERIVED, f), os.path.join(td, f), shallow=False)
                for f in sorted(os.listdir(td))}
    out["rebuild_identical"] = same

    # 3. brief counts
    csv.field_size_limit(10 ** 8)
    with open(os.path.join(C.RAW, "clinvar_OI_genes.variant_summary.tsv"), encoding="utf-8") as f:
        rd = csv.DictReader(f, delimiter="\t")
        n_raw = 0
        asm = Counter()
        genes = set()
        for r in rd:
            n_raw += 1
            asm[r["Assembly"]] += 1
            genes.add(r["GeneSymbol"])
    gn_counts = {}
    for g in C.GENES:
        with open(os.path.join(C.RAW, f"gnomad_r4_{g}.json"), encoding="utf-8") as f:
            gn_counts[g] = len(json.load(f)["data"]["gene"]["variants"])
    cv = C.load_clinvar()
    gn = C.load_gnomad()
    counts = {
        "clinvar_raw_rows": n_raw, "clinvar_assemblies": dict(asm), "clinvar_gene_symbols": len(genes),
        "gnomad_variants": gn_counts,
        "clinvar_gly_rows": len(cv),
        "clinvar_missense": int((cv.variant_class == "missense").sum()),
        "clinvar_missense_helix": int(((cv.variant_class == "missense") & (cv.in_triple_helix == "1")).sum()),
        "clinvar_nonsense": int((cv.variant_class == "nonsense").sum()),
        "clinvar_ref_match": int((cv.ref_matches_uniprot == "1").sum()),
        "gnomad_gly_rows": len(gn),
        "gnomad_missense": int((gn.variant_class == "missense").sum()),
        "gnomad_missense_helix": int(((gn.variant_class == "missense") & (gn.in_triple_helix == "1")).sum()),
        "gnomad_nonsense": int((gn.variant_class == "nonsense").sum()),
    }
    expected = {"clinvar_raw_rows": 37116, "gnomad_variants": {"COL1A1": 8923, "COL1A2": 9445}, "clinvar_gly_rows": 1195,
                "clinvar_missense": 1166, "clinvar_missense_helix": 1079, "clinvar_nonsense": 29,
                "clinvar_ref_match": 1195, "gnomad_gly_rows": 565, "gnomad_missense": 532,
                "gnomad_missense_helix": 396, "gnomad_nonsense": 33, "clinvar_gene_symbols": 24}
    mism = {k: (counts[k], v) for k, v in expected.items() if counts[k] != v}
    out["brief_counts"] = counts
    out["brief_counts_mismatch"] = mism
    # sequence/helix checks
    hc = C.helix_coords()
    for g in C.GENES:
        s = C.helix_seq(g)
        out[f"{g}_helix"] = {"start": hc[g]["helix_start"], "end": hc[g]["helix_end"], "len": len(s),
                             "gly_every_third": all(s[i] == "G" for i in range(0, 1014, 3)),
                             "n_pro": s.count("P"), "first_triplets": s[:12], "last_triplets": s[-12:]}
    # residues just outside each helix (context for the derived COL1A2 boundary)
    for g in C.GENES:
        full = C.uniprot_seq(g)
        a, b = hc[g]["helix_start"], hc[g]["helix_end"]
        out[f"{g}_flanks"] = {"before": full[a - 13:a - 1], "after": full[b:b + 12]}

    # 4. units and labels
    u = C.build_units()
    u.to_csv(os.path.join(C.TABLES, "units.tsv"), sep="\t", index=False)
    cls = u.groupby(["gene", "cls"]).size().unstack(fill_value=0)
    out["units_total"] = len(u)
    out["class_counts"] = {g: {k: int(v) for k, v in row.items()} for g, row in cls.iterrows()}
    out["class_counts_all"] = {k: int(v) for k, v in u.cls.value_counts().items()}
    out["pos_crit_only_vs_pop"] = int((u.pos_crit & ~u["pop"]).sum())
    out["pop_only_ac_ge2"] = int(((u.cls == "POP_only") & (u.ac >= 2)).sum())
    pop = u[u["pop"]]
    out["pop_ac_distribution"] = {
        "n": len(pop), "singletons": int((pop.ac == 1).sum()), "frac_singleton": float((pop.ac == 1).mean()),
        "ac_2_4": int(pop.ac.between(2, 4).sum()), "ac_5_plus": int((pop.ac >= 5).sum()), "max": int(pop.ac.max()),
        "pop_only_frac_singleton": float((u[u.cls == "POP_only"].ac == 1).mean()),
        "overlap_frac_singleton": float((u[u.cls == "overlap"].ac == 1).mean()),
        "frac_pop_also_plp": float(pop.pos_any.mean()),
    }
    pop0 = u[u["pop"] & (u.triplet_phase == 0)]
    out["pop_ac_distribution_glyxy_only"] = {
        "n": len(pop0), "singletons": int((pop0.ac == 1).sum()), "frac_singleton": float((pop0.ac == 1).mean()),
        "pct_singleton": float(100 * (pop0.ac == 1).mean()), "n_also_plp": int(pop0.pos_any.sum()),
        "pct_also_plp": float(100 * pop0.pos_any.mean())}
    # alt residue by class (mutational opportunity audit)
    alt = u.groupby(["cls", "alt_aa"]).size().unstack(fill_value=0)
    alt.to_csv(os.path.join(C.TABLES, "p0_alt_by_class.tsv"), sep="\t")
    ts = u.groupby("cls").ts.agg(["mean", "size"])
    out["transition_fraction_by_class"] = {k: {"frac_ts": float(r["mean"]), "n": int(r["size"])} for k, r in ts.iterrows()}
    out["ts_ambiguous_units"] = int(u.ts_ambiguous.sum())
    # review status composition of POS
    out["pos_review_status"] = {k: int(v) for k, v in
                                u[u.pos_any].cv_review.value_counts().head(10).items()}
    # lethal tag counts (positions not inspected here)
    for g in C.GENES:
        x = u[(u.gene == g) & u.pos_any]
        out[f"{g}_lethal_tags_among_POS"] = {"lethal_specific_plp": int(x.lethal_specific_plp.sum()),
                                             "lethal_any_plp": int(x.lethal_any_plp.sum()), "n_pos": len(x)}
    # weak-tag audit: rows where build script's II tag fires on non-OI text
    cvr = cv[(cv.variant_class == "missense") & (cv.in_triple_helix == "1")]
    weak_vs = Counter()
    for tags, ph in zip(cvr.condition_tags_weak, cvr.phenotypes):
        la, ls = C.lethal_flags(ph)
        weak_vs[("weakII" if "II_perinatal_lethal" in tags else "noII", "lethal_any" if la else "not")] += 1
    out["weak_tag_vs_strict_lethal_rows"] = {f"{a}/{b}": v for (a, b), v in weak_vs.items()}

    # 5. holdout
    hb = C.holdout_blocks()
    out["holdout_blocks"] = hb
    out["holdout_triplet_ranges"] = {g: [[b * 10 + 1, min(b * 10 + 10, 338)] for b in bl] for g, bl in hb.items()}
    hcount = u.groupby(["holdout", "cls"]).size().unstack(fill_value=0)
    out["class_counts_by_split"] = {("holdout" if h else "dev"): {k: int(v) for k, v in r.items()}
                                    for h, r in hcount.iterrows()}

    with open(os.path.join(C.TABLES, "p0_audit.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))
    if mism or (isinstance(out["checksums_oi_collagen"], dict) and out["checksums_oi_collagen"]["bad"]) \
            or not all(same.values()):
        print("P0 STOP: audit did not reproduce", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
