"""Molecular consequence of the LRP6 c.845-1G>A splice variant.

Derives the protein consequence of exon 5 skipping, the features it removes, its
distance to binding partners in experimental structures, the profile of the removed
region, and the two models used for molecular dynamics. Inputs are the Ensembl CDS
and exon map, the UniProt feature table, the AlphaFold model and the PDB entries.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import requests
from Bio.Seq import Seq

from .protein import deletion_glyco_change
from .structure import scan_pdb_entries
from .utils import LOG, read_json, require, write_json

ENSEMBL = "https://rest.ensembl.org"
AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
       "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
       "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val"}


# ---------------------------------------------------------------- transcript

def exon_map(cfg) -> pd.DataFrame:
    """Coding block of every exon of the MANE transcript, with its codon range."""
    out = cfg.processed("exon_map.csv")
    if out.exists():
        return pd.read_csv(out)
    tx = cfg["project"]["ensembl_transcript"]
    d = requests.get(f"{ENSEMBL}/lookup/id/{tx}", params={"expand": 1},
                     headers={"content-type": "application/json"}, timeout=120).json()
    cds_s, cds_e = d["Translation"]["start"], d["Translation"]["end"]
    exons = sorted(d["Exon"], key=lambda e: -e["start"] if d["strand"] == -1 else e["start"])
    rows, c = [], 0
    for i, e in enumerate(exons, 1):
        s, en = max(e["start"], cds_s), min(e["end"], cds_e)
        if s > en:
            rows.append({"exon": i, "g_start": e["start"], "g_end": e["end"],
                         "coding_nt": 0, "c_start": None, "c_end": None})
            continue
        n = en - s + 1
        rows.append({"exon": i, "g_start": e["start"], "g_end": e["end"], "coding_nt": n,
                     "c_start": c + 1, "c_end": c + n,
                     "codon_start": (c + 3) // 3, "codon_end": (c + n + 2) // 3,
                     "in_frame": n % 3 == 0})
        c += n
    df = pd.DataFrame(rows)
    df.to_csv(out, index=False)
    return df


def cds_sequence(cfg) -> str:
    out = cfg.processed("cds.txt")
    if out.exists():
        return out.read_text().strip()
    tx = cfg["project"]["ensembl_transcript"]
    seq = requests.get(f"{ENSEMBL}/sequence/id/{tx}", params={"type": "cds"},
                       headers={"content-type": "text/plain"}, timeout=120).text.strip()
    out.write_text(seq)
    return seq


def _nmd(ex: pd.DataFrame, skipped_exon: int, mut: str, wt: str, first: int) -> bool:
    """50-nt rule: a premature stop more than 50 nt upstream of the last exon-exon junction
    of the skipped transcript triggers NMD. An in-frame skip with no stop does not."""
    if "*" not in mut:
        return False
    stop_c = 3 * mut.index("*") + 1
    coding = ex[(ex.exon != skipped_exon) & (ex.coding_nt > 0)].sort_values("exon")
    last_junction_c = int(coding.coding_nt.iloc[:-1].sum())
    return stop_c < last_junction_c - 50


def splice_consequence(cfg, info, skipped_exon: int = 5) -> dict:
    """Exact protein consequence of skipping one exon, in HGVS terms."""
    ex = exon_map(cfg)
    row = ex[ex.exon == skipped_exon].iloc[0]
    c_start, c_end, n = int(row.c_start), int(row.c_end), int(row.coding_nt)
    cds = cds_sequence(cfg)
    wt = str(Seq(cds).translate()).rstrip("*")
    skipped = cds[:c_start - 1] + cds[c_end:]
    mut = str(Seq(skipped[:len(skipped) // 3 * 3]).translate()).rstrip("*")
    first = next((k for k in range(min(len(wt), len(mut))) if wt[k] != mut[k]), len(mut))
    lost = len(wt) - len(mut)
    # a simple deletion satisfies mut[first:] == wt[first + lost:]; otherwise delins
    if mut[first:] == wt[first + lost:]:
        a, b = first + 1, first + lost                      # 1-based, inclusive
        hgvs_p = f"p.({AA3[wt[a - 1]]}{a}_{AA3[wt[b - 1]]}{b}del)"
        removed = list(range(a, b + 1))
    else:
        a, b = first + 1, first + lost + 1
        hgvs_p = (f"p.({AA3[wt[a - 1]]}{a}_{AA3[wt[b - 1]]}{b}delins{AA3[mut[first]]})")
        removed = list(range(a, b + 1))
    out = {
        "skipped_exon": skipped_exon,
        "coding_nt_removed": n,
        "in_frame": n % 3 == 0,
        "c_range": f"c.{c_start}_{c_end}del",
        "hgvs_c_variant": cfg["splice_variant"]["hgvs_c"],
        "hgvs_p": hgvs_p,
        "residues_removed": removed,
        "n_residues_lost": lost,
        "protein_len_wt": len(wt), "protein_len_mut": len(mut),
        "percent_of_protein_lost": round(100 * lost / len(wt), 2),
        "junction_residue": f"{AA3[mut[first]]}{first + 1} (wild-type {AA3[wt[first + lost]]}{first + lost + 1})",
        "is_simple_deletion": mut[first:] == wt[first + lost:],
        "premature_stop": "*" in mut,
        "nmd_predicted": _nmd(ex, skipped_exon, mut, wt, first),
    }
    write_json(out, cfg.results("deletion_consequence.json"))
    LOG.info("Exon %d skipping: %d nt, in-frame=%s -> %s (%d residues lost, %.1f%% of protein)",
             skipped_exon, n, out["in_frame"], hgvs_p, lost, out["percent_of_protein_lost"])
    return out


# ---------------------------------------------------------------- what is lost

def lost_features(cfg, info, residues: list[int]) -> dict:
    """Domains, disulfides, glycosylation and cysteines inside the removed block."""
    rset = set(residues)
    entry = read_json(require(cfg.raw("uniprot.json"), "download"))
    domains = []
    for f in entry.get("features", []):
        if f["type"] not in ("Domain", "Region", "Repeat"):
            continue
        s, e = int(f["location"]["start"]["value"]), int(f["location"]["end"]["value"])
        ov = len(rset & set(range(s, e + 1)))
        if ov:
            domains.append({"type": f["type"], "name": f.get("description", ""), "start": s, "end": e,
                            "residues_in_deletion": ov, "domain_length": e - s + 1,
                            "fraction_removed": round(ov / (e - s + 1), 3)})
    ss_lost = [(a, b) for a, b in info.disulfide_pairs if a in rset and b in rset]
    ss_broken = [(a, b) for a, b in info.disulfide_pairs if (a in rset) != (b in rset)]
    cys = [p for p in residues if info.sequence[p - 1] == "C"]
    motifs_lost, motifs_gained = deletion_glyco_change(info, rset)
    out = {
        "domains_overlapping": domains,
        "disulfides_entirely_lost": ss_lost,
        "disulfides_broken_leaving_orphan_cys": ss_broken,
        "orphan_cysteines": sorted({a for a, b in ss_broken if a not in rset}
                                   | {b for a, b in ss_broken if b not in rset}),
        "cysteines_removed": cys,
        "n_cysteines_removed": len(cys),
        "glyco_sites_removed": sorted(p for p in info.glyco_sites if p in rset),
        "glyco_motifs_lost_at_junction": motifs_lost,
        "glyco_motifs_gained_at_junction": motifs_gained,
        "sequence_removed": "".join(info.sequence[p - 1] for p in residues),
    }
    write_json(out, cfg.results("deletion_lost_features.json"))
    LOG.info("Removed: %s | %d disulfides lost %s | %d Cys | orphan Cys: %s",
             ", ".join(f"{d['name']} ({d['fraction_removed']:.0%})" for d in domains) or "no annotated domain",
             len(ss_lost), ss_lost, len(cys), out["orphan_cysteines"] or "none")
    return out


def _block_coverage(cfg, info, pdb_id: str, chain_name: str, block: set) -> int:
    """How many residues of the block are actually modelled in this LRP6 chain."""
    import gemmi
    from .structure import _polymer_residues, map_chain_to_uniprot
    path = cfg.raw("pdb", f"{pdb_id}.cif")
    if not path.exists():
        return 0
    st = gemmi.make_structure_from_block(gemmi.cif.read(str(path)).sole_block())
    st.remove_alternative_conformations()
    for chain in st[0]:
        if chain.name != chain_name:
            continue
        residues = _polymer_residues(chain)
        seq = gemmi.one_letter_code([r.name for r in residues]).upper()
        mapping = map_chain_to_uniprot(seq, info.sequence, min_len=4)
        return len(set(mapping.values()) & block)
    return 0


def interface_check(cfg, info, residues: list[int], cutoffs=(5.0, 8.0, 12.0),
                    min_block_fraction: float = 0.9) -> pd.DataFrame:
    """Closest approach of each binding partner to the removed block.

    A partner is assessable in an entry that also has an LRP6 chain modelling at least
    90% of the block. Distances are recorded up to features.interface_max_dist_a; an
    assessable partner with no atom in that range is reported as beyond it.
    """
    chains, contacts = scan_pdb_entries(cfg, info)
    rset = set(residues)
    cap = float(cfg["features"]["interface_max_dist_a"])
    lr = chains[chains.role == "LRP6"]
    cand = lr[(lr.uniprot_start <= min(rset)) | (lr.uniprot_end >= max(rset))]
    cand = cand[(cand.uniprot_start <= max(rset)) & (cand.uniprot_end >= min(rset))]
    cover = {(r.pdb, r.chain): _block_coverage(cfg, info, r.pdb, r.chain, rset) for r in cand.itertuples()}
    resolving = {k: v for k, v in cover.items() if v >= min_block_fraction * len(rset)}
    entries_ok = {p for p, _ in resolving}
    partners = chains[chains.role == "partner"]
    inside = contacts[contacts.uniprot_pos.isin(rset)]
    rows = []
    for partner, g in partners.groupby("category"):
        present = set(g.pdb)
        ok = present & entries_ok
        hit = inside[(inside.partner == partner) & inside.pdb.isin(ok)]
        rows.append({"partner": partner,
                     "structures": len(present),
                     "structures_resolving_region": len(ok),
                     "region_resolved": bool(ok),
                     "closest_approach_a": round(hit.min_dist.min(), 2) if len(hit) else np.nan,
                     "beyond_recorded_range": bool(ok) and not len(hit),
                     **{f"residues_within_{c:.0f}A": int(hit[hit.min_dist <= c].uniprot_pos.nunique())
                        for c in cutoffs}})
    df = pd.DataFrame(rows).sort_values("partner")
    df.to_csv(cfg.results("deletion_interface_check.csv"), index=False)
    tested = df[df.region_resolved]
    measured = tested.dropna(subset=["closest_approach_a"])
    summary = {
        "lrp6_chains_total": int(len(lr)),
        "block_fraction_required": min_block_fraction,
        "chains_spanning_region": len(resolving),
        "entries_spanning_region": len(entries_ok),
        "entries_spanning_region_ids": sorted(entries_ok),
        "partner_bound_entries": int(partners.pdb.nunique()),
        "entries_resolving_region": int(len(entries_ok & set(partners.pdb))),
        "partners_total": int(len(df)),
        "partners_testable": int(len(tested)),
        "partners_tested": sorted(tested.partner),
        "partners_not_resolved": sorted(df[~df.region_resolved].partner),
        "partners_beyond_recorded_range": sorted(tested[tested.beyond_recorded_range].partner),
        "recorded_range_a": cap,
        "closest_approach_a": float(measured.closest_approach_a.min()) if len(measured) else None,
        "closest_partner": (measured.loc[measured.closest_approach_a.idxmin(), "partner"]
                            if len(measured) else None),
        "residues_within_8A": int(df["residues_within_8A"].sum()),
    }
    write_json(summary, cfg.results("deletion_interface_summary.json"))
    LOG.info("Removed block modelled in %d LRP6 chains in %d PDB entries; %d of %d partners assessable "
             "(%s; beyond %.0f A: %s); nearest partner atom %.1f A (%s)",
             len(resolving), len(entries_ok), summary["partners_testable"], summary["partners_total"],
             ", ".join(summary["partners_tested"]), cap,
             ", ".join(summary["partners_beyond_recorded_range"]) or "none",
             summary["closest_approach_a"], summary["closest_partner"])
    return df


def _ectodomain(info, max_pos: int) -> tuple[int, int]:
    """Ectodomain range from the UniProt annotation: after the signal peptide, before TM."""
    tm = info.domains.get("TM")
    start = info.domains.get("SP", (1, 19))[1] + 1
    end = (tm[0] - 1) if tm else int(max_pos)
    return int(start), int(end)


def _compare(inside: pd.Series, rest: pd.Series, digits: int) -> dict:
    """Block against comparator. The Mann-Whitney p is descriptive, because
    neighbouring residues are not independent."""
    from scipy.stats import mannwhitneyu
    inside, rest = inside.dropna(), rest.dropna()
    p = float(mannwhitneyu(inside, rest).pvalue) if len(inside) > 2 and len(rest) > 2 else None
    return {"region_mean": round(float(inside.mean()), digits),
            "rest_mean": round(float(rest.mean()), digits),
            "region_median": round(float(inside.median()), digits),
            "rest_median": round(float(rest.median()), digits),
            "n_region": int(len(inside)), "n_rest": int(len(rest)), "mannwhitney_p": p}


def region_profile(cfg, info, residues: list[int]) -> dict:
    """AlphaFold confidence, burial and variant content of the removed block.

    Confidence and burial are read for every residue of the AlphaFold model and
    compared with the rest of the ectodomain, which excludes the disordered
    cytoplasmic tail.
    """
    from .features_3d import residue_features
    res = residue_features(cfg)
    v = pd.read_csv(require(cfg.processed("variants.csv"), "variants"))
    rset = set(residues)
    e0, e1 = _ectodomain(info, res.pos.max())
    block = res[res.pos.isin(rset)]
    rest = res[res.pos.between(e0, e1) & ~res.pos.isin(rset)]
    vin = v[v.pos.isin(rset)]
    plddt = _compare(block.plddt, rest.plddt, 1)
    buried = _compare(block.buried, rest.buried, 3)
    plp = vin[vin.clinvar_any_plp.fillna(False).astype(bool)]
    out = {
        "comparator": "rest of the ectodomain",
        "ectodomain_range": [e0, e1],
        "plddt": plddt, "buried": buried,
            "mean_plddt_region": plddt["region_mean"], "mean_plddt_rest_ectodomain": plddt["rest_mean"],
        "mean_buried_region": buried["region_mean"], "mean_buried_rest_ectodomain": buried["rest_mean"],
        "n_residues_region": plddt["n_region"], "n_residues_rest_ectodomain": plddt["n_rest"],
        "missense_variants_in_region": int(len(vin)),
        "clinvar_in_region": vin.clinvar_class.value_counts().to_dict(),
        "plp_missense_in_region": int(len(plp)),
        "plp_missense_in_region_ids": plp.variant.tolist(),
        "missense_variants_in_protein": int(len(v)),
        "clinvar_submitted_in_protein": int((v.clinvar_class != "none").sum()),
        "clinvar_submitted_in_region": int((vin.clinvar_class != "none").sum()),
        "gnomad_missense_in_region": int((vin.gnomad_af > 0).sum()),
        "max_gnomad_af_in_region": float(vin.gnomad_af.max()) if len(vin) else 0.0,
    }
    write_json(out, cfg.results("deletion_region_profile.json"))
    LOG.info("Region profile (all %d block residues vs %d rest-of-ectodomain residues): pLDDT %.1f vs "
             "%.1f; burial %.3f vs %.3f; %d ClinVar P/LP missense in the block",
             plddt["n_region"], plddt["n_rest"], plddt["region_mean"], plddt["rest_mean"],
             buried["region_mean"], buried["rest_mean"], len(plp))
    return out


# ---------------------------------------------------------------- model for MD

def build_models(cfg, info, residues: list[int], unit: str = "E1"):
    """Wild-type and deleted models of the affected unit for MD, cut from the
    AlphaFold model. The deleted model omits the removed residues and is not
    re-predicted."""
    import gemmi
    start, end = info.domains[unit]
    span = range(start, end + 1)
    out_wt = cfg.processed("structures", f"DEL_{unit}_WT.pdb")
    out_del = cfg.processed("structures", f"DEL_{unit}_del.pdb")
    out_wt.parent.mkdir(parents=True, exist_ok=True)
    rset = set(residues)
    for path, drop in ((out_wt, set()), (out_del, rset)):
        st = gemmi.read_structure(str(require(cfg.raw("alphafold_model.pdb"), "download")))
        st.remove_hydrogens()
        kept = [r for r in st[0][0] if r.seqid.num in span and r.seqid.num not in drop]
        # split the chain at backbone breaks so that no artificial bond is created
        segs, cur, prev = [], [], None
        for r in kept:
            if prev is not None:
                c, n = prev.find_atom("C", "*"), r.find_atom("N", "*")
                if c is None or n is None or c.pos.dist(n.pos) > 2.0:
                    segs.append(cur); cur = []
            cur.append(r); prev = r
        if cur:
            segs.append(cur)
        new_st = gemmi.Structure()
        model = gemmi.Model("1")
        for name, seg in zip("ABCDEFGH", [s for s in segs if len(s) >= 3]):
            ch = gemmi.Chain(name)
            for r in seg:
                ch.add_residue(r.clone())
            model.add_chain(ch)
        new_st.add_model(model)
        new_st.setup_entities()
        new_st.write_pdb(str(path), gemmi.PdbWriteOptions(minimal=True))
        LOG.info("  %s: %d chain segment(s), %d residues", path.name,
                 len([s for s in segs if len(s) >= 3]), sum(len(s) for s in segs if len(s) >= 3))
    LOG.info("Models written: %s (wild type) and %s (deleted)", out_wt.name, out_del.name)
    return out_wt, out_del


def run(cfg, info, skipped_exon: int = 5) -> dict:
    cons = splice_consequence(cfg, info, skipped_exon)
    res = cons["residues_removed"]
    lost = lost_features(cfg, info, res)
    iface = interface_check(cfg, info, res)
    prof = region_profile(cfg, info, res)
    pack = module_packing(cfg, info, res)
    from .packing_pdb import module_packing_pdb
    pack_exp = module_packing_pdb(cfg, info, res)
    from .junction import junction_geometry
    junc = junction_geometry(cfg, info, res)
    cons_sc = conservation(cfg, info, res)
    build_models(cfg, info, res)
    summary = {"consequence": cons, "lost": lost, "profile": prof, "packing": pack,
               "packing_experimental": pack_exp, "junction_geometry": junc,
               "conservation": cons_sc, "interface": iface.to_dict("records")}
    write_json(summary, cfg.results("deletion_summary.json"))
    return summary


# ---------------------------------------------------------------- module packing

def module_packing(cfg, info, residues: list[int], unit: str = "E1") -> dict:
    """Heavy-atom contacts and buried surface area between the removed module and
    the rest of its unit, from the AlphaFold model."""
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley
    from scipy.spatial import cKDTree

    st = PDBParser(QUIET=True).get_structure("af", str(require(cfg.raw("alphafold_model.pdb"), "download")))
    chain = st[0]["A"]
    start, end = info.domains[unit]
    rset = set(residues)
    mod = [r for r in chain if r.id[1] in rset]
    rest = [r for r in chain if start <= r.id[1] <= end and r.id[1] not in rset]
    if not mod or not rest:
        return {}
    mod_atoms = np.array([a.coord for r in mod for a in r if a.element != "H"])
    rest_atoms = np.array([a.coord for r in rest for a in r if a.element != "H"])
    rest_res = [r.id[1] for r in rest for a in r if a.element != "H"]
    tree = cKDTree(rest_atoms)
    pairs = tree.query_ball_point(mod_atoms, r=4.5)
    n_contacts = sum(len(p) for p in pairs)
    partners = sorted({rest_res[i] for p in pairs for i in p})

    # buried surface area: SASA of the parts alone minus SASA in the assembled unit
    sr = ShrakeRupley()

    def sasa(residues_subset):
        import copy
        sub = copy.deepcopy(st)
        ch = sub[0]["A"]
        keep = {r.id[1] for r in residues_subset}
        for r in [x for x in ch if x.id[1] not in keep]:
            ch.detach_child(r.id)
        sr.compute(sub[0], level="C")
        return sub[0]["A"].sasa

    s_mod, s_rest, s_unit = sasa(mod), sasa(rest), sasa(mod + rest)
    bsa = (s_mod + s_rest - s_unit) / 2.0
    out = {
        "unit": unit,
        "module_residues": len(mod), "rest_of_unit_residues": len(rest),
        "heavy_atom_contacts_within_4.5A": int(n_contacts),
        "contacting_residues_in_rest": len(partners),
        "contact_positions": partners,
        "buried_surface_area_a2": round(bsa, 1),
        "module_sasa_alone_a2": round(s_mod, 1),
        "fraction_of_module_surface_buried": round(bsa / s_mod, 3) if s_mod else None,
    }
    write_json(out, cfg.results("deletion_module_packing.json"))
    LOG.info("Module packing: %d heavy-atom contacts with %d residues of %s; %.0f A^2 buried "
             "(%.0f%% of the module's surface)", n_contacts, len(partners), unit, bsa,
             100 * out["fraction_of_module_surface_buried"])
    return out


def conservation(cfg, info, residues: list[int]) -> dict:
    """Conservation of the removed region: phyloP per residue, and the LRP5 paralogue.

    phyloP is read for every residue from the dbNSFP download, which lists every
    possible non-synonymous single-nucleotide change, so the comparison does not
    depend on which variants have been observed. Each residue takes the mean
    phyloP of the nucleotides of its codon at which a missense change is possible.
    The comparator is the rest of the ectodomain.
    """
    from .features_2d import position_phylop
    table = position_phylop(cfg, info)
    m = table.set_index("pos").phylop100
    e0, e1 = _ectodomain(info, m.index.max())
    rset = set(residues)
    inside = m[m.index.isin(rset)]
    rest = m[(m.index >= e0) & (m.index <= e1) & ~m.index.isin(rset)]
    cmp_ = _compare(inside, rest, 3)
    ecto = table[table.pos.between(e0, e1)].copy()
    ecto["in_block"] = ecto.pos.isin(rset)
    ecto["phylop100"] = ecto.phylop100.round(3)
    ecto.to_csv(cfg.results("deletion_conservation_per_residue.csv"), index=False)
    out = {"comparator": "rest of the ectodomain", "ectodomain_range": [e0, e1],
           "source": "dbNSFP, every possible missense change of the MANE transcript",
           "per_residue_rule": "mean phyloP 100-way over the nucleotides of the codon at which a "
                               "missense change is possible, each nucleotide counted once",
           "mean_phylop_region": cmp_["region_mean"], "mean_phylop_rest_ectodomain": cmp_["rest_mean"],
           "median_phylop_region": cmp_["region_median"],
           "median_phylop_rest_ectodomain": cmp_["rest_median"],
           "n_positions_region": cmp_["n_region"], "n_positions_rest": cmp_["n_rest"],
           "n_residues_in_block": len(rset),
           "n_residues_rest_ectodomain": (e1 - e0 + 1) - len(rset),
           "mannwhitney_p": cmp_["mannwhitney_p"]}
    # paralogue: LRP5 (O75197) has the same four propeller-EGF units
    try:
        r = requests.get("https://rest.uniprot.org/uniprotkb/O75197.json", timeout=90).json()
        lrp5 = r["sequence"]["value"]
        from Bio.Align import PairwiseAligner
        from Bio.Align import substitution_matrices
        al = PairwiseAligner()
        al.mode = "local"
        al.substitution_matrix = substitution_matrices.load("BLOSUM62")
        al.open_gap_score, al.extend_gap_score = -11, -1
        module = "".join(info.sequence[p0 - 1] for p0 in residues)
        aln = al.align(module, lrp5)[0]
        ident = sum(1 for x, y in zip(aln[0], aln[1]) if x == y and x != "-")
        out.update(lrp5_identity_percent=round(100 * ident / len(module), 1),
                   lrp5_aligned_region=f"{aln.aligned[1][0][0] + 1}-{aln.aligned[1][-1][-1]}")
    except Exception as err:                                   # noqa: BLE001
        LOG.warning("LRP5 comparison skipped: %s", err)
    write_json(out, cfg.results("deletion_conservation.json"))
    p = out["mannwhitney_p"]
    LOG.info("Conservation: phyloP %.2f at %d block positions against %.2f at %d rest-of-ectodomain "
             "positions (p=%s); LRP5 identity %s%%", out["mean_phylop_region"], out["n_positions_region"],
             out["mean_phylop_rest_ectodomain"], out["n_positions_rest"],
             f"{p:.2g}" if p is not None else "na", out.get("lrp5_identity_percent", "na"))
    return out
