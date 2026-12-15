"""Packing of the removed module in an experimental structure.

The AlphaFold-based calculation in `deletion.module_packing` is restricted to the
PE1 unit, so it cannot see the PE1-PE2 interface, and it rests on a prediction.
This step repeats the same calculation on an experimental structure that resolves
the removed block together with PE2 (default PDB 3S94 chain A, the LRP6 E1E2
fragment), and reports the module's contacts and buried surface against
beta-propeller 1, against PE2, and against both.

Two numbers come out of it: a check that the predicted packing against the
propeller is reproduced in the crystal, and the inter-pair contribution that the
PE1-only calculation omits.
"""

from __future__ import annotations

import copy

import numpy as np

from .utils import LOG, download_file, read_json, require, write_json

PDB_ID = "3S94"
PDB_URL = "https://files.rcsb.org/download/3S94.pdb"
CHAIN = "A"
CUTOFF = 4.5


def _heavy(residues):
    atoms, owner = [], []
    for r in residues:
        for a in r:
            if a.element == "H":
                continue
            atoms.append(a.coord)
            owner.append(r.id[1])
    return np.array(atoms), owner


def module_packing_pdb(cfg, info, residues: list[int], pdb_id: str = PDB_ID,
                       chain_id: str = CHAIN) -> dict:
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley
    from scipy.spatial import cKDTree

    path = cfg.raw(f"{pdb_id}.pdb")
    download_file(PDB_URL.replace(PDB_ID, pdb_id), path, False)
    st = PDBParser(QUIET=True).get_structure(pdb_id, str(require(path, "download")))
    model = st[0]
    # keep one chain, drop waters, ligands and hydrogens
    for ch in [c for c in model if c.id != chain_id]:
        model.detach_child(ch.id)
    chain = model[chain_id]
    for r in [r for r in chain if r.id[0] != " "]:
        chain.detach_child(r.id)

    p0, p1 = info.domains["E1"][0], min(residues) - 1          # beta-propeller 1
    e0, e1 = max(residues) + 1, info.domains["E2"][1]          # PE2
    rset = set(residues)

    mod = [r for r in chain if r.id[1] in rset]
    prop = [r for r in chain if p0 <= r.id[1] <= p1]
    pe2 = [r for r in chain if e0 <= r.id[1] <= e1]
    if not mod or not prop:
        LOG.warning("%s chain %s does not resolve the block; packing check skipped",
                    pdb_id, chain_id)
        return {}

    sr = ShrakeRupley()

    def sasa(subset):
        sub = copy.deepcopy(model)
        ch = sub[chain_id]
        keep = {r.id[1] for r in subset}
        for r in [x for x in ch if x.id[1] not in keep]:
            ch.detach_child(r.id)
        sr.compute(sub, level="C")
        return sub[chain_id].sasa

    s_mod = sasa(mod)

    def against(partner, label):
        if not partner:
            return None
        a_mod, _ = _heavy(mod)
        a_par, own = _heavy(partner)
        tree = cKDTree(a_par)
        pairs = tree.query_ball_point(a_mod, r=CUTOFF)
        n = sum(len(p) for p in pairs)
        touched = sorted({own[i] for p in pairs for i in p})
        bsa = (s_mod + sasa(partner) - sasa(mod + partner)) / 2.0
        return {
            "partner": label,
            "partner_residues_resolved": len(partner),
            f"heavy_atom_contacts_within_{CUTOFF}A": int(n),
            "contacting_residues_in_partner": len(touched),
            "contact_positions": touched,
            "buried_surface_area_a2": round(bsa, 1),
            "fraction_of_module_surface_buried": round(bsa / s_mod, 3) if s_mod else None,
        }

    out = {
        "source": f"PDB {pdb_id} chain {chain_id}",
        "cutoff_a": CUTOFF,
        "module_range": [min(residues), max(residues)],
        "module_residues_resolved": len(mod),
        "module_residues_expected": len(residues),
        "module_sasa_alone_a2": round(s_mod, 1),
        "propeller1_range": [p0, p1],
        "pe2_range": [e0, e1],
        "vs_propeller1": against(prop, "beta-propeller 1"),
        "vs_pe2": against(pe2, "PE2"),
        "vs_both": against(prop + pe2, "beta-propeller 1 + PE2"),
    }

    # side-by-side with the AlphaFold calculation
    af_file = cfg.results("deletion_module_packing.json")
    if af_file.exists():
        af = read_json(af_file)
        v = out["vs_propeller1"]
        out["alphafold_comparison"] = {
            "alphafold_contacts": af.get("heavy_atom_contacts_within_4.5A"),
            "experimental_contacts": v[f"heavy_atom_contacts_within_{CUTOFF}A"],
            "alphafold_contacting_residues": af.get("contacting_residues_in_rest"),
            "experimental_contacting_residues": v["contacting_residues_in_partner"],
            "alphafold_bsa_a2": af.get("buried_surface_area_a2"),
            "experimental_bsa_a2": v["buried_surface_area_a2"],
            "shared_contact_positions": sorted(
                set(af.get("contact_positions", [])) & set(v["contact_positions"])),
            "alphafold_only": sorted(
                set(af.get("contact_positions", [])) - set(v["contact_positions"])),
            "experimental_only": sorted(
                set(v["contact_positions"]) - set(af.get("contact_positions", []))),
        }

    write_json(out, cfg.results("deletion_module_packing_experimental.json"))
    v, w = out["vs_propeller1"], out["vs_pe2"]
    LOG.info("Packing in %s chain %s: %d contacts / %d residues / %.0f A^2 against propeller 1; "
             "%s against PE2",
             pdb_id, chain_id, v[f"heavy_atom_contacts_within_{CUTOFF}A"],
             v["contacting_residues_in_partner"], v["buried_surface_area_a2"],
             "none" if not w else "%d contacts / %d residues / %.0f A^2" % (
                 w[f"heavy_atom_contacts_within_{CUTOFF}A"],
                 w["contacting_residues_in_partner"], w["buried_surface_area_a2"]))
    return out
