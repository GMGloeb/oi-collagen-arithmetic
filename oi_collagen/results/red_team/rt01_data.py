"""Red team step 1: independent re-derivation of the unit table, classes, holdout and audit counts.

Reads only derived/ TSVs (and the helix coordinates JSON). Does not import any analyst module.
Writes red_team/rt01_units.tsv and red_team/rt01_data.json. Research only; not medical advice.
"""
import csv
import json
import os
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
DER = os.path.join(PROJ, "derived")
TAB = os.path.join(PROJ, "results", "tables")

PLP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
VUSC = {"Uncertain significance", "Conflicting classifications of pathogenicity"}
CRIT = {"criteria provided, single submitter", "criteria provided, multiple submitters, no conflicts",
        "reviewed by expert panel", "practice guideline"}


def read_tsv(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def is_transition(a, b):
    return int({a, b} in ({"A", "G"}, {"C", "T"}))


def my_lethal(pheno):
    """Independent parse: (lethal_any, lethal_specific)."""
    entries = [e.strip().lower() for e in pheno.replace(";", "|").split("|") if e.strip()]
    lethal = other = False
    for e in entries:
        is_l = ("perinatal lethal" in e) or ("osteogenesis imperfecta" in e and any(
            e.endswith(s) or (s + " ") in e or (s + ",") in e for s in ("type ii", "type iia", "type iib", "type iic", "type 2")))
        # 'type iii' / 'type iii/iv' must not count as type ii
        if ("type iii" in e or "type iv" in e) and "perinatal" not in e:
            is_l = False
        is_o = False
        if "osteogenesis imperfecta" in e and not is_l:
            for s in ("type i", "type 1", "type iii", "type 3", "type iv", "type 4"):
                if (e.endswith(s) or (s + " ") in e or (s + ",") in e or (s + "/") in e):
                    is_o = True
            if "normal sclerae" in e:
                is_o = True
        lethal |= is_l
        other |= is_o
    return lethal, lethal and not other


def main():
    hc = json.load(open(os.path.join(DER, "collagen_I_helix_coordinates.json")))
    cv = read_tsv(os.path.join(DER, "clinvar_gly_substitutions_COL1A1_COL1A2.tsv"))
    gn = read_tsv(os.path.join(DER, "gnomad_v4_gly_substitutions_COL1A1_COL1A2.tsv"))
    U = defaultdict(lambda: dict(cv_rows=0, plp=False, vus=False, plp_crit=False, ac=0, gn_rows=0, ts_cv=set(),
                                 ts_gn=set(), leth_spec_plp=False, leth_any_plp=False, helix_pos_cv=set()))
    n_cv_used = 0
    for r in cv:
        if r["variant_class"] != "missense" or r["in_triple_helix"] != "1":
            continue
        n_cv_used += 1
        k = (r["gene"], int(r["protein_pos"]), r["alt_aa"])
        u = U[k]
        u["cv_rows"] += 1
        sig = r["clinical_significance"]
        if sig in PLP:
            u["plp"] = True
            if r["review_status"] in CRIT:
                u["plp_crit"] = True
            la, ls = my_lethal(r["phenotypes"])
            u["leth_any_plp"] |= la
            u["leth_spec_plp"] |= ls
        if sig in VUSC:
            u["vus"] = True
        u["ts_cv"].add(is_transition(r["ref"], r["alt"]))
        u["helix_pos_cv"].add(r["helix_pos"])
    n_gn_used = 0
    for r in gn:
        if r["variant_class"] != "missense" or r["in_triple_helix"] != "1":
            continue
        n_gn_used += 1
        ac = int(r["ac_total"]) if r["ac_total"] != "" else 0
        k = (r["gene"], int(r["protein_pos"]), r["alt_aa"])
        if ac < 1 and k not in U:
            continue  # unit not observed anywhere
        u = U[k]
        u["ac"] += ac
        if ac >= 1:
            u["gn_rows"] += 1
            _, _, ref, alt = r["variant_id"].split("-")
            u["ts_gn"].add(is_transition(ref, alt))
    hb = {}
    rng = np.random.default_rng(20261128)
    for g in ("COL1A1", "COL1A2"):
        hb[g] = sorted(int(b) for b in rng.choice(34, size=7, replace=False))
    rows = []
    for (g, p, a), u in sorted(U.items()):
        hp = p - hc[g]["helix_start"] + 1
        assert 1 <= hp <= 1014
        for h in u["helix_pos_cv"]:
            assert h == "" or int(h) == hp, (g, p, h, hp)
        phase = (hp - 1) % 3
        t = (hp - 1) // 3 + 1
        blk = (t - 1) // 10
        pos, pop = u["plp"], u["ac"] >= 1
        if phase != 0:
            cls = "XY_gly"
        elif pos and not pop:
            cls = "POS_only"
        elif pop and not pos:
            cls = "POP_only"
        elif pos and pop:
            cls = "overlap"
        elif u["vus"]:
            cls = "VUS_conflict"
        else:
            cls = "other"
        ts = (max(u["ts_cv"]) if u["ts_cv"] else (max(u["ts_gn"]) if u["ts_gn"] else -1))
        rows.append(dict(gene=g, protein_pos=p, alt_aa=a, helix_pos=hp, phase=phase, triplet=t, block=blk,
                         holdout=int(blk in hb[g]), pos=int(pos), pos_crit=int(u["plp_crit"]), pop=int(pop), ac=u["ac"],
                         in_clinvar=int(u["cv_rows"] > 0), cls=cls, ts=ts, leth_spec_plp=int(u["leth_spec_plp"]),
                         leth_any_plp=int(u["leth_any_plp"]), pos_and_raw_cls=("XY_" + ("POS" if pos else "") + ("POP" if pop else "")) if phase else ""))
    with open(os.path.join(HERE, "rt01_units.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    def cnt(filt):
        return sum(1 for r in rows if filt(r))

    out = {"n_clinvar_rows_used": n_cv_used, "n_gnomad_rows_used": n_gn_used, "units_total": len(rows),
           "n_phase0_units": cnt(lambda r: r["phase"] == 0), "holdout_blocks": hb}
    classes = ["POS_only", "POP_only", "overlap", "VUS_conflict", "other", "XY_gly"]
    out["class_counts"] = {g: {c: cnt(lambda r: r["gene"] == g and r["cls"] == c) for c in classes}
                           for g in ("COL1A1", "COL1A2")}
    out["class_counts_all"] = {c: cnt(lambda r: r["cls"] == c) for c in classes}
    out["split_counts"] = {s: {c: cnt(lambda r: r["holdout"] == h and r["cls"] == c) for c in classes}
                           for s, h in (("dev", 0), ("holdout", 1))}
    out["S1_dev_pos"] = cnt(lambda r: r["holdout"] == 0 and r["cls"] == "POS_only" and r["pos_crit"])
    out["S4_dev_pop_ac2"] = cnt(lambda r: r["holdout"] == 0 and r["cls"] == "POP_only" and r["ac"] >= 2)
    out["pop_only_ac_ge2_all"] = cnt(lambda r: r["cls"] == "POP_only" and r["ac"] >= 2)
    # XY glycines: what they would be
    out["xy_gly_detail"] = [dict(gene=r["gene"], protein_pos=r["protein_pos"], alt=r["alt_aa"], helix_pos=r["helix_pos"],
                                 pos=r["pos"], pop=r["pop"], ac=r["ac"]) for r in rows if r["cls"] == "XY_gly"]
    # gnomAD-observed Gly-X-Y units
    g0 = [r for r in rows if r["phase"] == 0 and r["pop"]]
    gall = [r for r in rows if r["pop"]]
    out["gnomad_obs_glyxy"] = {"n": len(g0), "also_plp": sum(r["pos"] for r in g0),
                               "frac_also_plp": sum(r["pos"] for r in g0) / len(g0),
                               "singletons": sum(r["ac"] == 1 for r in g0),
                               "frac_singleton": sum(r["ac"] == 1 for r in g0) / len(g0)}
    out["gnomad_obs_all_incl_xy"] = {"n": len(gall), "also_plp": sum(r["pos"] for r in gall),
                                     "frac_singleton": sum(r["ac"] == 1 for r in gall) / len(gall)}
    for c in ("POP_only", "overlap"):
        sub = [r for r in rows if r["cls"] == c]
        out[f"frac_singleton_{c}"] = sum(r["ac"] == 1 for r in sub) / len(sub)
    out["transition_fraction"] = {c: float(np.mean([r["ts"] for r in rows if r["cls"] == c])) for c in classes}
    out["max_ac_unit"] = max(((r["ac"], r["gene"], r["protein_pos"], r["alt_aa"], r["cls"]) for r in rows))
    # lethal tags among POS units (all units with P/LP, i.e. POS_only + overlap)
    for g in ("COL1A1", "COL1A2"):
        P = [r for r in rows if r["gene"] == g and r["pos"]]
        out[f"{g}_lethal_among_POS"] = {"n_pos": len(P), "specific": sum(r["leth_spec_plp"] for r in P),
                                        "any": sum(r["leth_any_plp"] for r in P)}
    a2 = [r for r in rows if r["gene"] == "COL1A2" and r["phase"] == 0 and r["pos"]]
    out["H3_a2_pos_triplets"] = len({r["triplet"] for r in a2})
    out["H3_a2_lethal_specific_triplets"] = len({r["triplet"] for r in a2 if r["leth_spec_plp"]})
    out["H3_a2_lethal_any_triplets"] = len({r["triplet"] for r in a2 if r["leth_any_plp"]})
    # PC3
    a1 = [r for r in rows if r["gene"] == "COL1A1" and r["pos"]]
    lo = [r for r in a1 if r["helix_pos"] <= 200]
    hi = [r for r in a1 if r["helix_pos"] > 200]
    out["PC3"] = {"1-200": [sum(r["leth_spec_plp"] for r in lo), len(lo)],
                  "201-1014": [sum(r["leth_spec_plp"] for r in hi), len(hi)]}
    # alt residue by class
    alts = sorted({r["alt_aa"] for r in rows})
    out["alt_by_class"] = {c: {a: cnt(lambda r: r["cls"] == c and r["alt_aa"] == a) for a in alts} for c in classes}
    # blocks with labelled dev units per chain (bootstrap unit count)
    out["dev_blocks_with_primary_units"] = {g: len({r["block"] for r in rows if r["gene"] == g and r["holdout"] == 0
                                                    and r["cls"] in ("POS_only", "POP_only")}) for g in ("COL1A1", "COL1A2")}
    out["holdout_blocks_with_primary_units"] = {g: len({r["block"] for r in rows if r["gene"] == g and r["holdout"] == 1
                                                        and r["cls"] in ("POS_only", "POP_only")}) for g in ("COL1A1", "COL1A2")}
    out["dev_pop_only_by_chain"] = {g: cnt(lambda r: r["gene"] == g and r["holdout"] == 0 and r["cls"] == "POP_only")
                                    for g in ("COL1A1", "COL1A2")}

    # ---- compare with the analyst's units.tsv ----
    an = read_tsv(os.path.join(TAB, "units.tsv"))
    A = {(r["gene"], int(r["protein_pos"]), r["alt_aa"]): r for r in an}
    M = {(r["gene"], r["protein_pos"], r["alt_aa"]): r for r in rows}
    diff = {"only_mine": sorted(set(M) - set(A)), "only_analyst": sorted(set(A) - set(M)), "cls": [], "holdout": [],
            "ac": [], "pos_crit": [], "lethal_specific": [], "lethal_any": [], "ts": []}
    for k in set(M) & set(A):
        m, a = M[k], A[k]
        if m["cls"] != a["cls"]:
            diff["cls"].append((k, m["cls"], a["cls"]))
        if bool(m["holdout"]) != (a["holdout"] == "True"):
            diff["holdout"].append(k)
        if m["ac"] != int(a["ac"]):
            diff["ac"].append((k, m["ac"], a["ac"]))
        if bool(m["pos_crit"]) != (a["pos_crit"] == "True"):
            diff["pos_crit"].append(k)
        if bool(m["leth_spec_plp"]) != (a["lethal_specific_plp"] == "True"):
            diff["lethal_specific"].append((k, m["leth_spec_plp"], a["lethal_specific_plp"]))
        if bool(m["leth_any_plp"]) != (a["lethal_any_plp"] == "True"):
            diff["lethal_any"].append((k, m["leth_any_plp"], a["lethal_any_plp"]))
        if m["ts"] != int(a["ts"]):
            diff["ts"].append((k, m["ts"], a["ts"]))
    out["diff_vs_analyst_units"] = {k: (len(v), [str(x) for x in v[:8]]) for k, v in diff.items()}
    p0 = json.load(open(os.path.join(TAB, "p0_audit.json")))
    out["matches_p0"] = {
        "class_counts": out["class_counts"] == {g: {c: p0["class_counts"][g].get(c, 0) for c in classes} for g in p0["class_counts"]},
        "class_counts_by_split": out["split_counts"] == {s: {c: p0["class_counts_by_split"][s].get(c, 0) for c in classes}
                                                         for s in ("dev", "holdout")},
        "holdout_blocks": out["holdout_blocks"] == p0["holdout_blocks"],
        "units_total": out["units_total"] == p0["units_total"],
    }
    with open(os.path.join(HERE, "rt01_data.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    for k in ("units_total", "n_phase0_units", "class_counts", "class_counts_all", "split_counts", "holdout_blocks",
              "S1_dev_pos", "S4_dev_pop_ac2", "gnomad_obs_glyxy", "gnomad_obs_all_incl_xy", "frac_singleton_POP_only",
              "frac_singleton_overlap", "transition_fraction", "max_ac_unit", "COL1A1_lethal_among_POS",
              "COL1A2_lethal_among_POS", "H3_a2_pos_triplets", "H3_a2_lethal_specific_triplets",
              "H3_a2_lethal_any_triplets", "PC3", "dev_blocks_with_primary_units", "holdout_blocks_with_primary_units",
              "dev_pop_only_by_chain", "xy_gly_detail", "diff_vs_analyst_units", "matches_p0"):
        print(k, json.dumps(out[k], default=str))


if __name__ == "__main__":
    main()
