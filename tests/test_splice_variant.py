"""Tests for the analysis the manuscript rests on: the splice consequence,
the PVS1 decision tree, the point arithmetic, and the MD size correction.

These run against the saved outputs in published_run/, so they also check that
the numbers reported in the paper are the ones the code produces.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from lrp6vs.acmg import POINTS, pvs1_splice, verdict
from lrp6vs.config import Config, load_config

ROOT = Path(__file__).resolve().parents[1]
PUBLISHED = ROOT / "published_run"


def published(name: str) -> dict:
    with open(PUBLISHED / name, encoding="utf-8") as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def cfg_published() -> Config:
    """The shipped config, with results pointed at the saved run."""
    cfg = load_config(ROOT / "config.yaml")
    cfg["paths"] = dict(cfg["paths"], results="published_run")
    return cfg


# ----------------------------------------------------------------- PVS1 tree

def test_pvs1_requires_rna_evidence():
    """Without a demonstrated RNA consequence PVS1 cannot go above moderate,
    however damaging the prediction looks."""
    strength, _ = pvs1_splice(in_frame=False, critical_region=True,
                              fraction_removed=0.5, rna_confirmed=False)
    assert strength == "moderate"


def test_pvs1_frameshift_is_very_strong():
    strength, _ = pvs1_splice(in_frame=False, critical_region=False,
                              fraction_removed=0.03, rna_confirmed=True)
    assert strength == "very_strong"


def test_pvs1_in_frame_critical_region_is_strong():
    """Only taken when the region is shown to be critical (Abou Tayoun footnote c)."""
    strength, _ = pvs1_splice(in_frame=True, critical_region=True,
                              fraction_removed=0.0273, rna_confirmed=True)
    assert strength == "strong"


@pytest.mark.parametrize("fraction,expected", [(0.25, "strong"), (0.11, "strong"),
                                               (0.10, "moderate"), (0.0273, "moderate")])
def test_pvs1_in_frame_without_critical_region_uses_the_10_percent_rule(fraction, expected):
    """Abou Tayoun et al. 2018: more than 10% removed -> strong, otherwise moderate."""
    strength, _ = pvs1_splice(in_frame=True, critical_region=False,
                              fraction_removed=fraction, rna_confirmed=True)
    assert strength == expected


def test_pvs1_not_applicable_when_exon_lof_is_common():
    strength, _ = pvs1_splice(in_frame=True, critical_region=False, fraction_removed=0.0273,
                              rna_confirmed=True, exon_lof_common=True)
    assert strength == "not_applied"


# ------------------------------------------------------- point arithmetic

def test_tavtigian_point_values():
    assert POINTS == {"very_strong": 8, "strong": 4, "moderate": 2, "supporting": 1}


@pytest.mark.parametrize("codes,expected", [
    (["moderate", "supporting"], 3),               # the LRP6 variant as classified
    (["moderate", "moderate"], 4),                 # PM2 at moderate instead
    (["strong", "supporting"], 5),                 # if the module is taken as critical
    (["strong", "moderate"], 6),                   # ... and PM2 at moderate as well
    (["very_strong", "moderate"], 10),
])
def test_points_sum(codes, expected):
    assert sum(POINTS[c] for c in codes) == expected


@pytest.mark.parametrize("points,expected", [
    (3, "Uncertain significance"), (5, "Uncertain significance"),
    (6, "Likely pathogenic"), (9, "Likely pathogenic"),
    (10, "Pathogenic"), (13, "Pathogenic"),
])
def test_classification_boundaries(points, expected):
    """Tavtigian 2018: pathogenic at 10, likely pathogenic at 6, VUS at 0 to 5."""
    assert verdict(points) == expected


# --------------------------------------------- the published classification

def test_published_classification_is_internally_consistent(cfg_published):
    a = published("acmg_classification.json")
    assert a["codes"][0] == "PVS1_moderate"
    assert a["codes"][1] == "PM2_" + cfg_published["splice_variant"]["pm2_strength"]
    expected = sum(POINTS[c.split("_", 1)[1]] for c in a["codes"])
    assert a["total_points"] == expected
    assert a["classification"] == verdict(expected)


def test_pm2_strength_does_not_change_the_verdict():
    """With PVS1 at moderate the variant is a VUS whichever PM2 strength is used."""
    a = published("acmg_classification.json")
    assert a["classification"] == "Uncertain significance"
    assert a["sensitivity_pm2_moderate"]["classification"] == "Uncertain significance"


def test_critical_region_uses_the_abou_tayoun_definition():
    """Structural features alone must not make the region 'critical'."""
    a = published("acmg_classification.json")
    assert a["critical_region"] is False
    assert all(not c["met"] for c in a["critical_region_criteria"])
    assert a["structural_context_not_used"], "structural context should still be reported"


# ------------------------------------------- sensitivity scenarios

def test_every_sensitivity_scenario_is_written_and_adds_up():
    """The paper quotes each scenario, so each must be in the output, not drawn by a figure."""
    a = published("acmg_classification.json")
    sc = a["sensitivity_scenarios"]
    assert len(sc) == 6
    assert sum(x["is_the_call"] for x in sc) == 1
    for x in sc:
        assert x["points"] == POINTS[x["pvs1"]] + POINTS[x["pm2"]]
        assert x["classification"] == verdict(x["points"])
    got = {(x["pvs1"], x["pm2"]): x["points"] for x in sc}
    assert got == {("moderate", "supporting"): 3, ("moderate", "moderate"): 4,
                   ("supporting", "supporting"): 2, ("supporting", "moderate"): 3,
                   ("strong", "supporting"): 5, ("strong", "moderate"): 6}


def test_only_strong_pvs1_with_moderate_pm2_leaves_uncertain_significance():
    """Taking the module as critical is not enough by itself: with PM2 at the strength
    ClinGen recommends the variant is still a VUS at five points."""
    a = published("acmg_classification.json")
    other = a["sensitivity_summary"]["scenarios_with_another_classification"]
    assert [(x["pvs1"], x["pm2"], x["points"], x["classification"]) for x in other] == \
        [("strong", "moderate", 6, "Likely pathogenic")]
    assert a["sensitivity_summary"]["n_same_classification_as_call"] == 5


def test_scenarios_follow_the_decision_tree():
    from lrp6vs.acmg import sensitivity_scenarios
    cons = published("deletion_consequence.json")
    site = published("variant_site_gnomad.json")
    sc = sensitivity_scenarios(cons, site, True, "moderate", "supporting", 3)
    assert {x["pvs1"] for x in sc} == {"supporting", "moderate", "strong"}
    assert {x["pm2"] for x in sc} == {"supporting", "moderate"}


# ------------------------------- published experiments on the removed region

def test_published_experiments_are_reported_whatever_the_judgement(cfg_published):
    """A study must appear in the output even when it is judged not to prove a
    critical role; the reader, not the code, decides whether the judgement holds."""
    from lrp6vs.acmg import load_functional_evidence
    ev = load_functional_evidence(cfg_published)
    assert "p.Tyr306His" in set(ev.subject)
    assert set(ev.establishes_critical_region) <= {"yes", "no"}
    assert (ev.reason.str.len() > 20).all(), "each judgement needs its reason"
    a = published("acmg_classification.json")
    crit = next(c for c in a["critical_region_criteria"] if "experimental" in c["criterion"])
    assert crit["studies_reported"] == len(ev) == len(a["experimental_evidence_on_region"])
    assert crit["value"] == int((ev.establishes_critical_region == "yes").sum())
    assert a["critical_region"] is (crit["value"] > 0 or any(
        c["met"] for c in a["critical_region_criteria"] if c is not crit))


def test_tyr306his_lies_inside_the_removed_block():
    c = published("deletion_consequence.json")
    assert 306 in c["residues_removed"]


# ------------------------------------------- ClinVar in the skipped exon

def test_clinvar_region_covers_all_variant_types():
    """The critical-region test needs every non-truncating record, not missense alone."""
    s = published("clinvar_region_summary.json")
    assert s["skipped_exon_interval_grch38"] == ["12", 12183980, 12184111]
    assert s["skipped_exon_interval_grch38"][2] - s["skipped_exon_interval_grch38"][1] + 1 == \
        published("deletion_consequence.json")["coding_nt_removed"]
    assert s["n_plp_non_truncating_in_exon"] == 0
    assert s["n_other_plp_at_canonical_splice_sites"] == 0
    prof = published("deletion_region_profile.json")
    assert s["n_missense_in_exon"] == prof["clinvar_submitted_in_region"]


def test_the_variants_own_record_has_one_submitter():
    """No independent laboratory has asserted pathogenicity for this variant."""
    vr = published("clinvar_region_summary.json")["variant_record"]
    assert vr["accession"] == "VCV001199176"
    assert vr["n_submitters"] == 1


def test_exon_interval_can_be_derived_from_the_variant_position(cfg_published, monkeypatch):
    """Acceptor variant on the minus strand: the exon starts one base 3' of it."""
    from lrp6vs import clinvar_region
    real = clinvar_region.read_json

    def without_bounds(path):
        d = real(path)
        if str(path).endswith("variant_site_gnomad.json"):
            d = {k: v for k, v in d.items() if not k.startswith("skipped_exon_g_")}
        return d
    monkeypatch.setattr(clinvar_region, "read_json", without_bounds)
    iv = clinvar_region.exon_interval(cfg_published)
    assert (iv["start"], iv["end"]) == (12183980, 12184111)


def test_unobserved_lof_variants_are_counted_apart():
    s = published("variant_site_gnomad.json")
    observed = [v for v in s["exon_lof_variants"] if v["ac"] > 0]
    assert s["exon_lof_observed_count"] == len(observed) <= s["exon_lof_count"]
    assert published("acmg_classification.json")["exon_lof_observed_in_gnomad"] == len(observed)


def test_pm1_is_reported_as_not_met():
    import csv
    with open(PUBLISHED / "acmg_evidence.csv", encoding="utf-8") as fh:
        rows = {r["code"]: r for r in csv.DictReader(fh)}
    assert rows["PM1"]["strength"] == "not met"
    for code in ("PM4", "PS3", "PP3", "PP4", "BS2"):
        assert code in rows, f"{code} should be listed as considered"
    a = published("acmg_classification.json")
    assert not any(c.startswith("PM1") for c in a["codes"])


def test_pp1_not_applied_with_one_affected_carrier(cfg_published):
    fam = cfg_published["splice_variant"]["family"]
    assert fam["affected_carriers"] < 2
    a = published("acmg_classification.json")
    assert not any(c.startswith("PP1") for c in a["codes"])


# --------------------------------------------------- gnomAD at the site

def test_site_position_is_derived_from_the_exon_map():
    s = published("variant_site_gnomad.json")
    assert s["gnomad_id"] == "12-12184112-C-T"
    assert s["present_in_gnomad"] is False
    assert s["coverage"]["exome"]["mean_depth"] >= 20
    assert s["coverage"]["genome"]["mean_depth"] >= 20


# ----------------------------------------------- splice consequence arithmetic

def test_deletion_is_in_frame_and_escapes_nmd():
    c = published("deletion_consequence.json")
    assert c["coding_nt_removed"] % 3 == 0
    assert c["in_frame"] is True
    assert c["premature_stop"] is False
    assert c["nmd_predicted"] is False


def test_residue_and_length_arithmetic_agree():
    c = published("deletion_consequence.json")
    assert c["coding_nt_removed"] == 3 * c["n_residues_lost"]
    assert len(c["residues_removed"]) == c["n_residues_lost"]
    assert c["protein_len_mut"] == c["protein_len_wt"] - c["n_residues_lost"]
    pct = 100 * c["n_residues_lost"] / c["protein_len_wt"]
    assert c["percent_of_protein_lost"] == pytest.approx(pct, abs=0.01)
    assert c["percent_of_protein_lost"] < 10, "the PVS1 10% rule depends on this"


def test_whole_egf_module_is_removed():
    lost = published("deletion_lost_features.json")
    dom = lost["domains_overlapping"][0]
    assert dom["name"] == "EGF-like 1"
    assert dom["fraction_removed"] == 1.0
    assert len(lost["disulfides_entirely_lost"]) == 3
    assert lost["n_cysteines_removed"] == 6


def test_no_orphan_cysteine_is_left_behind():
    """Both partners of every lost disulfide go together, so the shortened
    protein has no unpaired cysteine to misfold on."""
    lost = published("deletion_lost_features.json")
    assert lost["orphan_cysteines"] == []
    assert lost["disulfides_broken_leaving_orphan_cys"] == []
    paired = {c for pair in lost["disulfides_entirely_lost"] for c in pair}
    assert paired <= set(lost["cysteines_removed"])



def test_deletion_breaks_a_motif_at_the_junction():
    """A kept Asn whose N-x-S/T motif is broken by the residues joined after the block."""
    from lrp6vs.protein import ProteinInfo, deletion_glyco_change
    info = ProteinInfo(accession="toy", sequence="AANATGGGGGAAX", glyco_sites={3})
    lost, gained = deletion_glyco_change(info, set(range(4, 10)))  # AAN + GAAX: N-G-A
    assert [(g["asn"], g["motif_wild_type"], g["motif_variant"]) for g in lost] == [(3, "NAT", "NGA")]
    assert gained == []


def test_asn281_loses_its_motif():
    g = published("deletion_lost_features.json")["glyco_motifs_lost_at_junction"]
    assert [(x["asn"], x["motif_wild_type"], x["motif_variant"], x["annotated_site"]) for x in g] == \
        [(281, "NAT", "NGA", True)]
    assert published("deletion_lost_features.json")["glyco_sites_removed"] == []

def test_deleted_region_touches_no_binding_partner():
    import csv
    with open(PUBLISHED / "deletion_interface_check.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert rows, "the interface check should cover every partner"
    for r in rows:
        assert int(r["residues_within_8A"]) == 0, f"{r['partner']} contacts the deleted region"
    approaches = [float(r["closest_approach_a"]) for r in rows if r["closest_approach_a"]]
    assert min(approaches) > 12, "nearest partner atom should be well beyond contact range"


def test_partner_beyond_recorded_range_counts_as_assessed():
    """A partner modelled with the block but more than 30 A away was assessed and is
    far away; it must not be reported as unresolved (Frizzled-8 in 8CTG)."""
    s = published("deletion_interface_summary.json")
    assert "FZD" in s["partners_tested"]
    assert "FZD" in s["partners_beyond_recorded_range"]
    assert "FZD" not in s["partners_not_resolved"]


class _Residue(dict):
    """The parts of a Bio.PDB residue that _chain_ca reads."""

    def __init__(self, number, name):
        from types import SimpleNamespace
        super().__init__(CA=SimpleNamespace(coord=float(number)))
        self.id, self.name = (" ", number, " "), name

    def get_resname(self):
        return self.name


def test_flanking_distance_reads_uniprot_numbers_and_lrp6_only():
    """4DG6 and 5GJE number the chain from the construct; WNT8 in 8CTG has residues 281 and 326."""
    from lrp6vs.junction import _chain_ca
    uniprot = "MGAVLRSLLACSFCVLLRAAPLLLYANRRDLRLVDATNGK"
    three = {"P": "PRO", "L": "LEU", "Y": "TYR", "A": "ALA", "N": "ASN", "R": "ARG", "D": "ASP"}
    construct = [_Residue(i + 1, three[c]) for i, c in enumerate(uniprot[20:32])]
    ca = _chain_ca(construct, uniprot)
    assert sorted(ca) == list(range(21, 33))
    assert ca[21] == 1.0
    partner = [_Residue(i + 1, "LYS") for i in range(40)]
    assert _chain_ca(partner, uniprot) == {}


def test_published_flanking_distance():
    j = published("deletion_junction_geometry.json")
    assert (j["n_chains_measured"], j["n_entries_measured"]) == (8, 6)
    assert [r["chain"] for r in j["per_chain"] if r["pdb"] == "8CTG"] == ["C"]
    assert (j["ca_distance_median_a"], j["ca_distance_min_a"], j["ca_distance_max_a"]) == (34.2, 33.85, 34.98)
    assert published("deletion_summary.json")["junction_geometry"] == j


def test_supplementary_md_table_matches_the_runs():
    import pandas as pd
    full = pd.read_csv(PUBLISHED / "deletion_md_runs.csv")
    supp = pd.read_csv(PUBLISHED / "supplementary_md_per_replica.csv")
    assert "seconds" not in supp.columns
    assert len(supp) == len(full) == 10
    assert ((supp.rmsd_mean - full.rmsd_mean).abs() <= 0.00501).all()


def test_in_frame_skip_has_no_nmd():
    from lrp6vs.deletion import _nmd
    import pandas as pd
    ex = pd.DataFrame({"exon": [1, 2, 3], "coding_nt": [99, 99, 99]})
    assert _nmd(ex, 2, "MAAAA", "MAAAA", 0) is False
    assert _nmd(ex, 2, "MA*AA", "MAAAA", 0) is True     # stop at c.7, last junction at c.99


# ------------------------------------------------------- conservation

def test_phylop_counts_each_nucleotide_once():
    """phyloP belongs to the nucleotide. Three changes listed at one nucleotide
    must weigh the same as one change listed at another."""
    import pandas as pd
    from lrp6vs.features_2d import phylop_per_residue
    rec = pd.DataFrame({"pos": [10, 10, 10, 10, 11],
                        "genomic_pos": [100, 100, 100, 101, 103],
                        "phylop100": [2.0, 2.0, 2.0, 8.0, 5.0]})
    out = phylop_per_residue(rec).set_index("pos")
    assert out.loc[10, "phylop100"] == pytest.approx(5.0)      # (2 + 8) / 2, not (2+2+2+8) / 4
    assert out.loc[10, "n_nucleotides"] == 2
    assert out.loc[11, "phylop100"] == pytest.approx(5.0)


def test_conservation_covers_every_residue():
    """The comparison must not depend on which variants have been observed: every
    residue of the block and of the comparator has a score, the cysteines included."""
    import pandas as pd
    c = published("deletion_conservation.json")
    assert c["n_positions_region"] == c["n_residues_in_block"] == 44
    assert c["n_positions_rest"] == c["n_residues_rest_ectodomain"]
    table = pd.read_csv(PUBLISHED / "deletion_conservation_per_residue.csv")
    e0, e1 = c["ectodomain_range"]
    assert sorted(table.pos) == list(range(e0, e1 + 1))
    block = table[table.in_block]
    cys = set(published("deletion_lost_features.json")["cysteines_removed"])
    assert len(cys) == 6 and cys <= set(block.pos)
    assert block.phylop100.mean() == pytest.approx(c["mean_phylop_region"], abs=1e-3)
    assert table[~table.in_block].phylop100.mean() == pytest.approx(c["mean_phylop_rest_ectodomain"], abs=1e-3)


# ------------------------------------------------- the MD size correction

def test_md_metrics_are_restricted_to_shared_residues():
    """The two systems differ in size. Comparing whole-structure RMSD or Rg
    measures that difference, not the deletion. analyse() must select on the
    residues the systems share."""
    src = (ROOT / "lrp6vs" / "deletion_md.py").read_text(encoding="utf-8")
    body = src.split("def analyse(")[1].split("\ndef ")[0]
    for sel in ("name CA", "backbone", "not element H"):
        line = [ln for ln in body.splitlines() if sel in ln and "select" in ln]
        assert line, f"no selection found for {sel}"
        assert all("resSeq" in ln for ln in line), \
            f"selection for {sel} is not restricted to the shared residues"


def test_hodges_lehmann_interval():
    """Exact interval for 5 v 5: P(U <= 2) = 4/252, so the interval runs from the
    3rd to the 23rd of the 25 ordered differences, at 96.8% coverage."""
    from lrp6vs.deletion_md import _exact_u_null, hodges_lehmann
    null = _exact_u_null(5, 5)
    assert null.sum() == pytest.approx(1.0)
    assert null[:3].sum() == pytest.approx(4 / 252)
    r = hodges_lehmann([0, 1, 2, 3, 4], [10, 11, 12, 13, 14])
    assert r["shift"] == 10
    assert r["ci_level"] == pytest.approx(1 - 8 / 252)
    assert (r["ci_low"], r["ci_high"]) == (7, 13)


def test_md_stats_reproduce_the_summary():
    s = published("deletion_md_stats.json")
    for k, r in s["metrics"].items():
        assert r.get("matches_summary", True), k


def test_figure7_handles_a_missing_summary(tmp_path):
    """The MD is optional, so the figure stage must not fail without it."""
    from lrp6vs import figures_md
    cfg = load_config(ROOT / "config.yaml")
    cfg.root = tmp_path
    cfg["paths"] = dict(cfg["paths"], results="results")
    assert figures_md.figure7(cfg) is None
