"""Geometry of the junction the deletion creates.

p.(Ala282_Asp325del) joins the residue before the removed block directly to the
residue after it. This step measures how far apart those two residues are in the
wild-type structures, which sets a lower bound on the rearrangement the variant
protein must undergo: consecutive Ca atoms in a peptide chain sit about 3.8 A
apart, so any larger separation has to be closed by moving the flanking domains.

Measured in every PDB entry that resolves both flanking residues, so the result
does not rest on one crystal form or on a prediction.
"""

from __future__ import annotations

import numpy as np

from .utils import LOG, download_file, write_json

RCSB = "https://files.rcsb.org/download/{}.pdb"
CA_STEP_A = 3.8          # consecutive Ca-Ca distance in a polypeptide
EXTENDED_A = 3.5         # rise per residue in a fully extended chain


def _chain_ca(chain):
    out = {}
    for r in chain:
        if r.id[0] != " " or "CA" not in r:
            continue
        out[r.id[1]] = r["CA"].coord
    return out


def junction_geometry(cfg, residues: list[int], entries: list[str] | None = None) -> dict:
    from Bio.PDB import PDBParser

    d0, d1 = min(residues), max(residues)
    left, right = d0 - 1, d1 + 1          # 281 and 326 for exon 5

    if entries is None:
        import json
        f = cfg.results("deletion_interface_summary.json")
        entries = json.loads(f.read_text())["entries_spanning_region_ids"] if f.exists() else []

    parser = PDBParser(QUIET=True)
    rows = []
    for pdb_id in entries:
        path = cfg.raw(f"{pdb_id}.pdb")
        try:
            download_file(RCSB.format(pdb_id), path, False)
            st = parser.get_structure(pdb_id, str(path))
        except Exception as exc:                                  # noqa: BLE001
            LOG.warning("junction geometry: %s unavailable (%s)", pdb_id, exc)
            continue
        for chain in st[0]:
            ca = _chain_ca(chain)
            if left not in ca or right not in ca:
                continue
            dist = float(np.linalg.norm(ca[left] - ca[right]))
            rows.append({"pdb": pdb_id, "chain": chain.id,
                         "ca_distance_a": round(dist, 2)})

    if not rows:
        LOG.warning("junction geometry: no structure resolves both %d and %d", left, right)
        return {}

    dists = np.array([r["ca_distance_a"] for r in rows])
    median = float(np.median(dists))
    out = {
        "deleted_range": [d0, d1],
        "flanking_residues": [left, right],
        "n_chains_measured": len(rows),
        "n_entries_measured": len({r["pdb"] for r in rows}),
        "ca_distance_min_a": round(float(dists.min()), 2),
        "ca_distance_median_a": round(median, 2),
        "ca_distance_max_a": round(float(dists.max()), 2),
        "bonded_ca_distance_a": CA_STEP_A,
        "gap_to_close_a": round(median - CA_STEP_A, 2),
        "residues_needed_to_span_median": int(np.ceil(median / EXTENDED_A)),
        "residues_removed": len(residues),
        "per_chain": rows,
    }
    write_json(out, cfg.results("deletion_junction_geometry.json"))
    LOG.info("Junction geometry: residues %d and %d are %.1f A apart (median of %d chains in %d "
             "entries, range %.1f to %.1f); a peptide bond needs %.1f A, so the deletion has to "
             "close about %.0f A",
             left, right, median, out["n_chains_measured"], out["n_entries_measured"],
             out["ca_distance_min_a"], out["ca_distance_max_a"], CA_STEP_A, out["gap_to_close_a"])
    return out
