"""Structure helpers: AlphaFold domain models, PDB chain-to-UniProt mapping, partner contacts."""

from __future__ import annotations

import re

import gemmi
import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from scipy.spatial import cKDTree

from .utils import LOG, read_json, require

# Order matters: the first pattern that matches the entity description wins.
PARTNER_PATTERNS = [
    ("BINDER", r"antibody|\bfab\b|fab heavy|fab light|heavy chain|light chain|vhh|nanobody|scfv|darpin|"
               r"disulfide constrained|trypsin inhibitor|designed|monobody"),
    ("LRP6", r"lipoprotein receptor-related protein 6|\blrp6\b"),
    ("WNT", r"protein wnt|\bwnt-?\d"),
    ("FZD", r"frizzled"),
    ("DKK", r"dickkopf"),
    ("SOST", r"sclerostin"),
    ("WISE", r"sostdc1|\bwise\b|uterine sensitization"),
    ("KREMEN", r"kremen"),
    ("MESD", r"\bmesd\b|mesoderm development"),
    ("RSPO", r"r-spondin|rspo"),
    ("CACHD1", r"cache domain"),
    ("AXIN_GSK3", r"axin|gsk3|glycogen synthase kinase"),
    ("AP2", r"ap-2 complex|adaptor protein complex 2|ap2m1"),
]


def partner_category(description: str) -> str:
    d = (description or "").lower()
    for cat, pattern in PARTNER_PATTERNS:
        if re.search(pattern, d):
            return cat
    return "OTHER"


# ---------------------------------------------------------------- AlphaFold model

def _entity_info(block) -> dict:
    """auth chain id -> entity description."""
    desc = {r[0]: gemmi.cif.as_string(r[1]) for r in block.find("_entity.", ["id", "pdbx_description"])}
    out = {}
    for r in block.find("_entity_poly.", ["entity_id", "pdbx_strand_id"]):
        for ch in gemmi.cif.as_string(r[1]).split(","):
            out[ch.strip()] = desc.get(r[0], "")
    return out


def _resolution(block):
    for tag in ("_refine.ls_d_res_high", "_em_3d_reconstruction.resolution", "_reflns.d_resolution_high"):
        v = block.find_value(tag)
        try:
            return float(v)
        except (TypeError, ValueError):
            continue
    return np.nan


def _aligner():
    a = PairwiseAligner()
    a.mode = "local"
    a.match_score, a.mismatch_score = 2, -1
    a.open_gap_score, a.extend_gap_score = -5, -0.5
    return a


def map_chain_to_uniprot(chain_seq: str, uniprot_seq: str, min_len: int = 6, min_identity: float = 0.9):
    """Map chain residue index -> UniProt position (1-based); None if not LRP6."""
    if len(chain_seq) < min_len:
        return None
    try:
        aln = _aligner().align(chain_seq, uniprot_seq)[0]
    except IndexError:          # no alignment at all
        return None
    mapping, same, total = {}, 0, 0
    for (cs, ce), (us, ue) in zip(*aln.aligned):
        for k in range(ce - cs):
            mapping[cs + k] = us + k + 1
            total += 1
            same += chain_seq[cs + k] == uniprot_seq[us + k]
    if total < min_len or same / total < min_identity:
        return None
    return mapping


def _polymer_residues(chain):
    return [r for r in chain.get_polymer()]


def scan_pdb_entries(cfg, info, force: bool = False):
    """Find LRP6 chains and partner chains in every downloaded entry.

    Writes processed/pdb_chains.csv (one row per chain) and
    processed/pdb_interfaces.csv (LRP6 residue x partner chain minimum distance, <= 30 A).
    """
    chains_csv, contacts_csv = cfg.processed("pdb_chains.csv"), cfg.processed("pdb_interfaces.csv")
    if chains_csv.exists() and contacts_csv.exists() and not force:
        return pd.read_csv(chains_csv), pd.read_csv(contacts_csv)
    entries = read_json(require(cfg.raw("pdb_entries.json"), "download")) if cfg.raw("pdb_entries.json").exists() else []
    max_d = cfg["features"]["interface_max_dist_a"]
    chain_rows, contact_rows = [], []
    for pdb_id in entries:
        path = cfg.raw("pdb", f"{pdb_id}.cif")
        if not path.exists():
            continue
        block = gemmi.cif.read(str(path)).sole_block()
        st = gemmi.make_structure_from_block(block)
        st.remove_hydrogens()
        st.remove_alternative_conformations()
        method, res = block.find_value("_exptl.method"), _resolution(block)
        method = gemmi.cif.as_string(method) if method else ""
        descriptions = _entity_info(block)
        model = st[0]
        lrp6, partners = [], []
        for chain in model:
            residues = _polymer_residues(chain)
            if not residues:
                continue
            seq = gemmi.one_letter_code([r.name for r in residues]).upper()
            desc = descriptions.get(chain.name, "")
            named_lrp6 = partner_category(desc) == "LRP6"
            mapping = map_chain_to_uniprot(seq, info.sequence, min_len=4 if named_lrp6 else 6)
            row = {"pdb": pdb_id, "chain": chain.name, "description": desc, "method": method,
                   "resolution": res, "n_residues": len(residues)}
            if mapping:
                pos = sorted(mapping.values())
                row.update(role="LRP6", category="LRP6", uniprot_start=pos[0], uniprot_end=pos[-1])
                lrp6.append((chain.name, residues, mapping))
            elif named_lrp6:
                row.update(role="LRP6_unmapped", category="LRP6", uniprot_start=np.nan, uniprot_end=np.nan)
            else:
                cat = partner_category(desc)
                row.update(role="partner", category=cat, uniprot_start=np.nan, uniprot_end=np.nan)
                atoms = np.array([a.pos.tolist() for r in residues for a in r])
                if len(atoms):
                    partners.append((chain.name, cat, cKDTree(atoms)))
            chain_rows.append(row)
        for lchain, residues, mapping in lrp6:
            for pchain, cat, tree in partners:
                for idx, res_ in enumerate(residues):
                    if idx not in mapping:
                        continue
                    coords = np.array([a.pos.tolist() for a in res_])
                    d = float(tree.query(coords)[0].min())
                    if d <= max_d:
                        contact_rows.append({"pdb": pdb_id, "lrp6_chain": lchain, "partner_chain": pchain,
                                             "partner": cat, "auth_resid": res_.seqid.num,
                                             "uniprot_pos": mapping[idx], "min_dist": round(d, 2)})
    chains = pd.DataFrame(chain_rows)
    contacts = pd.DataFrame(contact_rows, columns=["pdb", "lrp6_chain", "partner_chain", "partner",
                                                   "auth_resid", "uniprot_pos", "min_dist"])
    chains.to_csv(chains_csv, index=False)
    contacts.to_csv(contacts_csv, index=False)
    LOG.info("PDB scan: %d chains, %d LRP6 chains, %d residue-partner contacts within %.0f A",
             len(chains), int((chains.get("role") == "LRP6").sum()) if len(chains) else 0, len(contacts), max_d)
    return chains, contacts
