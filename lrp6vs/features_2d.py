"""Step 3a: sequence-based (2D) features.

Predictor scores from dbNSFP (via MyVariant.info) on the MANE transcript,
AlphaMissense from AlphaFold DB, and simple amino-acid property changes.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from Bio.Align import substitution_matrices

from .utils import LOG, read_json, require, variant_name

# name: (direction, description). direction 1 = higher is more damaging.
FEATURES = {
    "revel": (1, "REVEL ensemble score (dbNSFP)"),
    "alphamissense": (1, "AlphaMissense pathogenicity (AlphaFold DB)"),
    "esm1b": (-1, "ESM1b protein language model score (lower = more damaging)"),
    "polyphen2_hdiv": (1, "PolyPhen-2 HumDiv"),
    "provean": (-1, "PROVEAN (lower = more damaging)"),
    "sift": (-1, "SIFT (lower = more damaging)"),
    "phylop100": (1, "phyloP 100-way vertebrate conservation"),
    "blosum62": (-1, "BLOSUM62 substitution score (lower = more unusual)"),
    "hydropathy_change": (1, "absolute Kyte-Doolittle hydropathy change"),
    "volume_change": (1, "absolute side-chain volume change (A^3)"),
    "charge_change": (1, "absolute charge change at pH 7"),
}

DBNSFP_MAP = {  # our name -> path inside the dbnsfp record
    "revel": ("revel", "score"),
    "alphamissense_dbnsfp": ("alphamissense", "score"),
    "esm1b": ("esm1b", "score"),
    "polyphen2_hdiv": ("polyphen2", "hdiv", "score"),
    "provean": ("provean", "score"),
    "sift": ("sift", "score"),
    "phylop100": ("phylop", "100way_vertebrate", "score"),
}

KYTE_DOOLITTLE = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4,
                  "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8,
                  "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
VOLUME = {"A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5, "Q": 143.8, "E": 138.4, "G": 60.1,
          "H": 153.2, "I": 166.7, "L": 166.7, "K": 168.6, "M": 162.9, "F": 189.9, "P": 112.7, "S": 89.0,
          "T": 116.1, "W": 227.8, "Y": 193.6, "V": 140.0}  # Zamyatnin 1972
CHARGE = {"D": -1, "E": -1, "K": 1, "R": 1}


def _get(d, path):
    for k in path:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


def _pick(value, idx):
    """dbNSFP stores one value per transcript in a list, or a single value."""
    if isinstance(value, list):
        if idx is not None and idx < len(value):
            value = value[idx]
        else:
            vals = [v for v in value if v not in (None, ".")]
            value = vals[0] if vals else None
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def _mane_missense(cfg, info) -> tuple[list, int]:
    """Every dbNSFP record that is a missense change of the MANE protein, as
    (hit, dbnsfp record, transcript index, ref, pos, alt), and the number of
    records on the MANE transcript that are not such a change."""
    tx = cfg["project"]["ensembl_transcript"]
    records, skipped = [], 0
    for hit in read_json(require(cfg.raw("dbnsfp_myvariant.json"), "download")):
        db = hit.get("dbnsfp", {})
        txs = _get(db, ("ensembl", "transcriptid"))
        txs = txs if isinstance(txs, list) else [txs]
        if tx not in txs:           # variant does not change the MANE transcript
            continue
        idx = txs.index(tx)
        found = None
        entries = db.get("aa") or []
        for aa in entries if isinstance(entries, list) else [entries]:
            ref, alt = aa.get("ref"), aa.get("alt")
            if not ref or not alt or ref == alt or "*" in (ref, alt) or "X" in (ref, alt):
                continue
            positions = aa.get("pos")
            positions = positions if isinstance(positions, list) else [positions]
            p = positions[idx] if idx < len(positions) else positions[0]
            if p is not None and info.ref_matches(ref, int(p)):
                found = (ref, int(p), alt)
                break
        if found is None:
            skipped += 1
            continue
        records.append((hit, db, idx) + found)
    return records, skipped


def parse_dbnsfp(cfg, info) -> pd.DataFrame:
    records, skipped = _mane_missense(cfg, info)
    rows = []
    for _hit, db, idx, ref, pos, alt in records:
        row = {"variant": variant_name(ref, pos, alt)}
        for name, path in DBNSFP_MAP.items():
            row[name] = _pick(_get(db, path), idx)
        rows.append(row)
    if skipped:
        LOG.info("dbNSFP: %d records are not a missense change of the MANE protein, skipped", skipped)
    df = pd.DataFrame(rows)
    return df.groupby("variant").mean(numeric_only=True).reset_index()


def phylop_per_residue(records: pd.DataFrame) -> pd.DataFrame:
    """One phyloP value per residue from per-variant records.

    `records` has one row per missense change with columns pos (residue),
    genomic_pos (nucleotide) and phylop100. phyloP is a score of the nucleotide,
    so each nucleotide is counted once, whatever the number of changes listed at
    it, and the residue takes the mean over its nucleotides.
    """
    r = records.dropna(subset=["phylop100"])
    per_nt = r.groupby(["pos", "genomic_pos"], as_index=False).phylop100.mean()
    out = per_nt.groupby("pos").phylop100.agg(phylop100="mean", n_nucleotides="size").reset_index()
    return out.astype({"pos": int, "n_nucleotides": int})


def _genomic_pos(variant_id: str):
    """Nucleotide position from a MyVariant id such as chr12:g.12121193T>A."""
    digits = ""
    for ch in str(variant_id).split("g.")[-1]:
        if not ch.isdigit():
            break
        digits += ch
    return int(digits) if digits else None


def position_phylop(cfg, info) -> pd.DataFrame:
    """phyloP 100-way for every residue of the MANE protein.

    dbNSFP lists every possible non-synonymous single-nucleotide change, so every
    codon is covered whether or not a variant has been observed in it. The
    nucleotides that enter are those at which a missense change is possible.
    """
    records, _ = _mane_missense(cfg, info)
    rec = pd.DataFrame([{"pos": pos, "ref": ref, "genomic_pos": _genomic_pos(hit.get("_id", "")),
                         "phylop100": _pick(_get(db, DBNSFP_MAP["phylop100"]), idx)}
                        for hit, db, idx, ref, pos, _alt in records]).dropna(subset=["genomic_pos"])
    out = phylop_per_residue(rec)
    return out.merge(rec.drop_duplicates("pos")[["pos", "ref"]], on="pos")[
        ["pos", "ref", "n_nucleotides", "phylop100"]]


def parse_alphamissense(cfg) -> pd.DataFrame:
    am = pd.read_csv(require(cfg.raw("alphamissense.csv"), "download"))
    am = am.rename(columns={"protein_variant": "variant", "am_pathogenicity": "alphamissense"})
    return am[["variant", "alphamissense"]]


def physchem(variants: pd.DataFrame) -> pd.DataFrame:
    blosum = substitution_matrices.load("BLOSUM62")
    out = variants[["variant", "ref", "alt"]].copy()
    out["blosum62"] = [float(blosum[r][a]) for r, a in zip(out.ref, out.alt)]
    out["hydropathy_change"] = [abs(KYTE_DOOLITTLE[a] - KYTE_DOOLITTLE[r]) for r, a in zip(out.ref, out.alt)]
    out["volume_change"] = [abs(VOLUME[a] - VOLUME[r]) for r, a in zip(out.ref, out.alt)]
    out["charge_change"] = [abs(CHARGE.get(a, 0) - CHARGE.get(r, 0)) for r, a in zip(out.ref, out.alt)]
    return out.drop(columns=["ref", "alt"])


def build_features_2d(cfg, info, variants: pd.DataFrame) -> pd.DataFrame:
    df = variants[["variant", "ref", "alt"]].copy()
    df = df.merge(parse_dbnsfp(cfg, info), on="variant", how="left")
    df = df.merge(parse_alphamissense(cfg), on="variant", how="left")
    df["alphamissense"] = df["alphamissense"].fillna(df.pop("alphamissense_dbnsfp"))
    df = df.merge(physchem(variants), on="variant", how="left")
    df = df[["variant"] + list(FEATURES)]
    df.to_csv(cfg.processed("features_2d.csv"), index=False)
    cover = df[list(FEATURES)].notna().mean().round(3).to_dict()
    LOG.info("2D features written. Share of variants with a value: %s", cover)
    return df
