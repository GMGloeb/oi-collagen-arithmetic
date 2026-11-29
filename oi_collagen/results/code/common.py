"""Shared loading, labelling and encoding for project #3 (collagen I Gly substitutions).

All paths are resolved relative to this file: results/code/common.py -> oi_collagen/.
Raw and derived inputs are read-only. Nothing here touches outcome labels beyond building them.
Research only; not medical advice.
"""
from __future__ import annotations

import json
import os
import re

import numpy as np
import pandas as pd

CODE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.dirname(CODE)
PROJECT = os.path.dirname(RESULTS)  # oi_collagen/
RAW = os.path.join(PROJECT, "raw")
DERIVED = os.path.join(PROJECT, "derived")
TABLES = os.path.join(RESULTS, "tables")
FIGURES = os.path.join(RESULTS, "figures")
os.makedirs(TABLES, exist_ok=True)
os.makedirs(FIGURES, exist_ok=True)

GENES = ["COL1A1", "COL1A2"]
CHAIN = {"COL1A1": "a1", "COL1A2": "a2"}
UNIPROT = {"COL1A1": "P02452", "COL1A2": "P08123"}
HELIX_LEN = 1014
N_TRIPLETS = 338
BLOCK_TRIPLETS = 10
N_BLOCKS = 34  # ceil(338 / 10); the last block has 8 triplets
HOLDOUT_SEED = 20261128
HOLDOUT_BLOCKS_PER_CHAIN = 7  # round(0.2 * 34)

PLP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
VUS_CONF = {"Uncertain significance", "Conflicting classifications of pathogenicity"}
CRITERIA_OK = {
    "criteria provided, single submitter",
    "criteria provided, multiple submitters, no conflicts",
    "reviewed by expert panel",
    "practice guideline",
}

# ---- residue scales (read from sources; see results/literature_checks.md) ----
# Kyte & Doolittle 1982 J Mol Biol 157:105-132 (doi:10.1016/0022-2836(82)90515-0);
# values read from IMGT Aide-memoire and cross-checked against Biopython Bio.SeqUtils.ProtParamData.kd.
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
      "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
# Zamyatnin 1972 Prog Biophys Mol Biol 24:107-123 residue volumes (A^3); read from IMGT and thegpm.org (agree).
# Residue volume = side-chain volume + constant backbone term; the constant cancels after window-mean removal.
VOL = {"A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5, "Q": 143.8, "E": 138.4, "G": 60.1, "H": 153.2,
       "I": 166.7, "L": 166.7, "K": 168.6, "M": 162.9, "F": 189.9, "P": 112.7, "S": 89.0, "T": 116.1, "W": 227.8,
       "Y": 193.6, "V": 140.0}
CHARGE = {a: 0.0 for a in KD}
CHARGE.update({"K": 1.0, "R": 1.0, "D": -1.0, "E": -1.0})
PRO = {a: (1.0 if a == "P" else 0.0) for a in KD}
GLY = {a: (1.0 if a == "G" else 0.0) for a in KD}
ENCODINGS = {"pro": PRO, "charge": CHARGE, "kd": KD, "vol": VOL, "gly": GLY}


def uniprot_seq(gene: str) -> str:
    with open(os.path.join(RAW, f"uniprot_{UNIPROT[gene]}.json"), encoding="utf-8") as f:
        return json.load(f)["sequence"]["value"]


def helix_coords() -> dict:
    with open(os.path.join(DERIVED, "collagen_I_helix_coordinates.json"), encoding="utf-8") as f:
        return json.load(f)


def helix_seq(gene: str) -> str:
    h = helix_coords()[gene]
    s = uniprot_seq(gene)[h["helix_start"] - 1: h["helix_end"]]
    assert len(s) == HELIX_LEN and all(s[i] == "G" for i in range(0, HELIX_LEN, 3)), gene
    return s


def encode(seq: str, enc: str) -> np.ndarray:
    table = ENCODINGS[enc]
    return np.array([table[a] for a in seq], dtype=float)


def holdout_blocks() -> dict:
    """Fixed holdout: 7 of 34 ten-triplet blocks per chain, seed 20261128, COL1A1 drawn first."""
    rng = np.random.default_rng(HOLDOUT_SEED)
    out = {}
    for g in GENES:
        out[g] = sorted(int(b) for b in rng.choice(N_BLOCKS, size=HOLDOUT_BLOCKS_PER_CHAIN, replace=False))
    return out


# ---- phenotype text parsing (stricter than build script's condition_tags_weak) ----
_OTHER_OI = re.compile(r"osteogenesis imperfecta(,)? type (i|1|iii|3|iv|4)\b|normal sclerae|type iii/iv|progressively deforming")
_LETHAL = re.compile(r"perinatal lethal|osteogenesis imperfecta,? type (ii|2)[abc]?\b")


def lethal_flags(phenotype_list: str) -> tuple[bool, bool]:
    """Return (lethal_any, lethal_specific) from a ClinVar PhenotypeList string.

    lethal_any: some listed condition names the perinatal-lethal form (OI type II, incl. IIA-C).
    lethal_specific: lethal_any and no other OI type (I, III, IV, normal sclerae) is listed.
    """
    entries = [e.strip().lower() for e in re.split(r"[|;]", phenotype_list) if e.strip()]
    lethal = any(_LETHAL.search(e) for e in entries)
    other = any(_OTHER_OI.search(e) and not _LETHAL.search(e) for e in entries)
    return lethal, lethal and not other


def transition(ref: str, alt: str) -> int:
    pur, pyr = set("AG"), set("CT")
    return int((ref in pur and alt in pur) or (ref in pyr and alt in pyr))


def load_clinvar() -> pd.DataFrame:
    cv = pd.read_csv(os.path.join(DERIVED, "clinvar_gly_substitutions_COL1A1_COL1A2.tsv"), sep="\t", dtype=str,
                     keep_default_na=False)
    return cv


def load_gnomad() -> pd.DataFrame:
    gn = pd.read_csv(os.path.join(DERIVED, "gnomad_v4_gly_substitutions_COL1A1_COL1A2.tsv"), sep="\t", dtype=str,
                     keep_default_na=False)
    return gn


def build_units() -> pd.DataFrame:
    """One row per unique (gene, protein_pos, alt_aa) helix Gly missense substitution seen in ClinVar or gnomAD.

    Label columns (pre-specified in PROTOCOL §3):
      pos_any   ClinVar P/LP at any review status (any row for the unit)
      pos_crit  ClinVar P/LP with review status 'criteria provided' or better (no conflicts)
      pop       gnomAD v4 ac_total >= 1 (summed over rows of the unit)
      label_primary: 1 = POS-only, 0 = POP-only, NaN = overlap / VUS / other (excluded from fitting)
    """
    K = ["gene", "protein_pos", "alt_aa"]
    hc = helix_coords()
    cv = load_clinvar()
    cv = cv[(cv.variant_class == "missense") & (cv.in_triple_helix == "1")].copy()
    cv["protein_pos"] = cv.protein_pos.astype(int)
    cv["plp"] = cv.clinical_significance.isin(PLP)
    cv["crit"] = cv.review_status.isin(CRITERIA_OK)
    cv["vus"] = cv.clinical_significance.isin(VUS_CONF)
    lf = cv.phenotypes.apply(lethal_flags)
    cv["lethal_any"] = [a for a, b in lf]
    cv["lethal_specific"] = [b for a, b in lf]
    cv["ts"] = [transition(r, a) for r, a in zip(cv.ref, cv.alt)]
    agg = cv.groupby(K).agg(
        cv_rows=("plp", "size"),
        pos_any=("plp", "any"),
        cv_vus_any=("vus", "any"),
        cv_sig=("clinical_significance", lambda s: "|".join(sorted(set(s)))),
        cv_review=("review_status", lambda s: "|".join(sorted(set(s)))),
        cv_ts=("ts", "max"),
        cv_ts_min=("ts", "min"),
    ).reset_index()
    pc = cv[cv.plp & cv.crit].groupby(K).size().rename("n_plp_crit").reset_index()
    agg = agg.merge(pc, on=K, how="left")
    agg["pos_crit"] = agg.n_plp_crit.fillna(0) > 0
    # lethal flags only from P/LP rows (H3 primary) and from any row (sensitivity)
    lp = cv[cv.plp].groupby(K).agg(lethal_specific_plp=("lethal_specific", "any"),
                                   lethal_any_plp=("lethal_any", "any")).reset_index()
    la = cv.groupby(K).agg(lethal_specific_allsig=("lethal_specific", "any"),
                           lethal_any_allsig=("lethal_any", "any")).reset_index()
    agg = agg.merge(lp, on=K, how="left").merge(la, on=K, how="left")

    gn = load_gnomad()
    gn = gn[(gn.variant_class == "missense") & (gn.in_triple_helix == "1")].copy()
    gn["protein_pos"] = gn.protein_pos.astype(int)
    gn["ac"] = gn.ac_total.astype(int)
    gn["ref"] = gn.variant_id.str.split("-").str[2]
    gn["alt"] = gn.variant_id.str.split("-").str[3]
    gn["ts"] = [transition(r, a) for r, a in zip(gn.ref, gn.alt)]
    gn_obs = gn[gn.ac >= 1]
    gagg = gn_obs.groupby(K).agg(ac=("ac", "sum"), gn_ts=("ts", "max"), gn_rows=("ac", "size")).reset_index()

    u = agg.merge(gagg, on=K, how="outer")
    u["ac"] = u.ac.fillna(0).astype(int)
    for c in ["pos_any", "pos_crit", "cv_vus_any", "lethal_specific_plp", "lethal_any_plp", "lethal_specific_allsig",
              "lethal_any_allsig"]:
        u[c] = u[c].astype("boolean").fillna(False).astype(bool)
    u["in_clinvar"] = u.cv_rows.notna()
    u["pop"] = u.ac >= 1
    u["chain"] = u.gene.map(CHAIN)
    u["helix_start"] = u.gene.map(lambda g: hc[g]["helix_start"])
    u["helix_pos"] = u.protein_pos - u.helix_start + 1
    assert u.helix_pos.between(1, HELIX_LEN).all()
    # Gly at the X or Y position of a triplet (phase 1/2) is not the obligatory Gly of Gly-X-Y.
    u["triplet_phase"] = (u.helix_pos - 1) % 3
    u["triplet"] = (u.helix_pos - 1) // 3 + 1  # 1..338
    u["block"] = (u.triplet - 1) // BLOCK_TRIPLETS  # 0..33
    hb = holdout_blocks()
    u["holdout"] = [b in hb[g] for g, b in zip(u.gene, u.block)]
    u["block_id"] = u.gene + ":" + u.block.astype(str)
    # transition flag: from ClinVar VCF alleles if present, else gnomAD
    u["ts"] = u.cv_ts.where(u.cv_ts.notna(), u.gn_ts).astype(int)
    u["ts_ambiguous"] = (u.cv_ts.notna() & (u.cv_ts != u.cv_ts_min))

    # classes
    u["cls"] = "other"
    u.loc[u.pos_any & ~u["pop"], "cls"] = "POS_only"
    u.loc[~u.pos_any & u["pop"], "cls"] = "POP_only"
    u.loc[u.pos_any & u["pop"], "cls"] = "overlap"
    u.loc[~u.pos_any & ~u["pop"] & u.cv_vus_any, "cls"] = "VUS_conflict"
    u.loc[u.triplet_phase != 0, "cls"] = "XY_gly"  # excluded from all analyses of Gly-X-Y glycines
    u["label_primary"] = np.where(u.cls == "POS_only", 1.0, np.where(u.cls == "POP_only", 0.0, np.nan))
    u = u.sort_values(["gene", "protein_pos", "alt_aa"]).reset_index(drop=True)
    return u


def ns_basis(x: np.ndarray, knots: np.ndarray) -> np.ndarray:
    """Natural cubic spline basis without intercept (ESL eq. 5.4-5.5): columns x, d_k - d_{K-1}.

    With K = 6 knots (2 boundary + 4 interior) this gives 5 columns = 5 df.
    """
    x = np.asarray(x, dtype=float)
    K = len(knots)
    xi = np.asarray(knots, dtype=float)

    def d(k):
        return (np.maximum(x - xi[k], 0) ** 3 - np.maximum(x - xi[K - 1], 0) ** 3) / (xi[K - 1] - xi[k])

    cols = [x]
    for k in range(K - 2):
        cols.append(d(k) - d(K - 2))
    B = np.column_stack(cols)
    return B


SPLINE_KNOTS = np.array([1.0, 1014 * 0.2, 1014 * 0.4, 1014 * 0.6, 1014 * 0.8, 1014.0])
