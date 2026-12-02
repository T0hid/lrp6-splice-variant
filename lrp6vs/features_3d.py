"""Step 3b: structure-based (3D) features.

From the AlphaFold model: confidence (pLDDT), burial, contact density.
From experimental complexes: distance to each binding partner (DKK1, SOST, Wnt, ...).
From UniProt: disulfide cysteines, new cysteines, N-glycosylation motif loss or gain.
"""

from __future__ import annotations


import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

from .protein import glyco_change
from .structure import scan_pdb_entries
from .utils import LOG, require

FEATURES = {
    "plddt": (1, "AlphaFold confidence (ordered, well-packed region)"),
    "buried": (1, "1 - relative solvent accessibility in the AlphaFold model"),
    "contact_density": (1, "number of C-alpha atoms within 10 A"),
    "interface_proximity": (1, "closeness to a natural binding partner in experimental structures"),
    "special_site": (1, "disulfide cysteine, new cysteine, or glycosylation motif change"),
}
FLAGS = ["disulfide_cys", "cys_gain", "glyco_loss", "glyco_gain"]

MAX_ASA = {"ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLN": 225, "GLU": 223, "GLY": 104,
           "HIS": 224, "ILE": 197, "LEU": 201, "LYS": 236, "MET": 224, "PHE": 240, "PRO": 159, "SER": 155,
           "THR": 172, "TRP": 285, "TYR": 263, "VAL": 174}  # Tien et al. 2013, theoretical


def residue_features(cfg) -> pd.DataFrame:
    """Per-position features from the full-length AlphaFold model."""
    st = PDBParser(QUIET=True).get_structure("af", str(require(cfg.raw("alphafold_model.pdb"), "download")))
    ShrakeRupley().compute(st[0], level="R")
    rows, cas = [], []
    for res in st[0]["A"]:
        if "CA" not in res:
            continue
        name = res.get_resname()
        rows.append({"pos": res.id[1], "plddt": res["CA"].get_bfactor(),
                     "rsa": min(res.sasa / MAX_ASA.get(name, 200), 1.0)})
        cas.append(res["CA"].coord)
    df = pd.DataFrame(rows)
    cas = np.array(cas)
    d = np.linalg.norm(cas[:, None, :] - cas[None, :, :], axis=-1)
    df["contact_density"] = (d < 10.0).sum(1) - 1
    df["buried"] = 1.0 - df.rsa
    return df


def interface_features(cfg, info) -> pd.DataFrame:
    """Per-position minimum distance to each partner type across all PDB entries."""
    chains, contacts = scan_pdb_entries(cfg, info)
    cap = cfg["features"]["interface_max_dist_a"]
    cutoff = cfg["features"]["interface_cutoff_a"]
    natural = set(cfg["features"]["natural_partners"]) | {"KREMEN", "CACHD1", "AXIN_GSK3", "AP2"}
    out = pd.DataFrame({"pos": np.arange(1, len(info.sequence) + 1)})
    if contacts.empty:
        out["interface_proximity"] = np.nan
        return out
    wide = contacts.groupby(["uniprot_pos", "partner"]).min_dist.min().unstack()
    wide.columns = [f"dist_{c}" for c in wide.columns]
    wide = wide.reset_index().rename(columns={"uniprot_pos": "pos"})
    out = out.merge(wide, on="pos", how="left")
    nat_cols = [f"dist_{c}" for c in natural if f"dist_{c}" in out]
    nat = out[nat_cols].min(axis=1) if nat_cols else pd.Series(np.nan, index=out.index)
    # covered = residue present in at least one experimental LRP6 chain
    lrp6 = chains[chains.role == "LRP6"]
    covered = np.zeros(len(out), bool)
    for s, e in zip(lrp6.uniprot_start, lrp6.uniprot_end):
        covered[int(s) - 1:int(e)] = True
    out["pdb_covered"] = covered
    out["dist_natural"] = nat
    out["interface_proximity"] = np.where(covered, 1 - np.minimum(nat.fillna(cap), cap) / cap, np.nan)
    out["interface_partners"] = [
        ",".join(c[5:] for c in nat_cols if pd.notna(row[c]) and row[c] <= cutoff) for _, row in out.iterrows()]
    return out


def variant_flags(info, variants: pd.DataFrame) -> pd.DataFrame:
    ss_cys = info.disulfide_cys()
    rows = []
    for v, ref, pos, alt in variants[["variant", "ref", "pos", "alt"]].itertuples(index=False):
        loss, gain = glyco_change(info, int(pos), alt)
        rows.append({"variant": v,
                     "disulfide_cys": int(ref == "C" and pos in ss_cys),
                     "cys_gain": int(alt == "C" and info.is_extracellular(int(pos))),
                     "glyco_loss": loss, "glyco_gain": gain})
    df = pd.DataFrame(rows)
    df["special_site"] = df[FLAGS].max(axis=1)
    return df


def build_features_3d(cfg, info, variants: pd.DataFrame) -> pd.DataFrame:
    res = residue_features(cfg).merge(interface_features(cfg, info), on="pos", how="outer")
    df = variants[["variant", "ref", "pos", "alt"]].merge(res, on="pos", how="left")
    df = df.merge(variant_flags(info, variants), on="variant", how="left")
    df = df.drop(columns=["ref", "pos", "alt"])
    df.to_csv(cfg.processed("features_3d.csv"), index=False)
    LOG.info("3D features written for %d variants (PDB coverage %.0f%%)",
             len(df), 100 * df.pdb_covered.fillna(False).astype(bool).mean())
    return df
