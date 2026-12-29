"""ACMG/AMP classification of the LRP6 splice variant.

PVS1 follows the ClinGen SVI decision tree (Abou Tayoun et al. 2018, Hum Mutat
39:1517) with the RNA result captured as PVS1 (RNA) as recommended by the ClinGen
SVI Splicing Subgroup (Walker et al. 2023, Am J Hum Genet 110:1046). For a canonical
splice variant whose RNA result is in-frame exon skipping, the tree is:

  is the removed region critical to protein function?
    yes -> PVS1_Strong
    no / not shown ->
      are LoF variants in this exon frequent in gnomAD, or is the exon absent from
      biologically relevant transcripts?
        yes -> PVS1 not applicable
        no  -> does the skip remove more than 10% of the protein?
                 yes -> PVS1_Strong
                 no  -> PVS1_Moderate

A region is critical to protein function when experimental evidence shows a
critical role or non-truncating pathogenic variants are present in it (Abou Tayoun
et al. 2018, Figure 1, footnote c). Structural features of the region are reported
as context and are not used for this call.

Published experiments on the region are listed by hand in
inputs/region_functional_evidence.csv, each with the curator's judgement of whether
it proves a critical role and the reason. The call uses that judgement, every study
is reported whatever the judgement, and the sensitivity scenarios show the
classification if the region is taken as critical (PVS1_Strong).

Points follow Tavtigian et al. 2018: very strong 8, strong 4, moderate 2,
supporting 1; pathogenic >= 10, likely pathogenic 6 to 9, VUS 0 to 5.
"""

from __future__ import annotations

import pandas as pd

from .utils import LOG, read_json, write_json

POINTS = {"very_strong": 8, "strong": 4, "moderate": 2, "supporting": 1}
STRENGTH_ORDER = ["supporting", "moderate", "strong", "very_strong"]


def verdict(points: int) -> str:
    return ("Pathogenic" if points >= 10 else "Likely pathogenic" if points >= 6
            else "Likely benign" if -6 <= points <= -1 else "Benign" if points < -6
            else "Uncertain significance")


def pvs1_splice(in_frame: bool, critical_region: bool, fraction_removed: float,
                rna_confirmed: bool, exon_lof_common: bool = False,
                exon_in_relevant_transcripts: bool = True) -> tuple[str, str]:
    """Return (strength, reasoning) for PVS1 on a canonical splice variant."""
    if not rna_confirmed:
        return "moderate", ("RNA consequence not demonstrated; PVS1 is not taken above moderate "
                            "on prediction alone")
    if not in_frame:
        return "very_strong", "Skipping shifts the reading frame and the transcript is predicted to undergo NMD"
    if critical_region:
        return "strong", ("In-frame skipping that removes a region shown to be critical to protein "
                          "function (pathogenic non-truncating variants or experimental evidence)")
    if exon_lof_common or not exon_in_relevant_transcripts:
        return "not_applied", ("Loss-of-function variants in this exon are frequent in the population, or "
                               "the exon is absent from biologically relevant transcripts")
    if fraction_removed > 0.10:
        return "strong", (f"In-frame skipping removing {fraction_removed:.1%} of the protein (more than "
                          "10%); no critical region shown")
    return "moderate", (f"In-frame skipping removing {fraction_removed:.2%} of the protein (less than 10%); "
                        "no pathogenic non-truncating variant lies in the region and no experimental "
                        "evidence proves that it is critical, so the 10% rule gives moderate")


EVIDENCE_COLUMNS = ["evidence_id", "level", "protein", "subject", "assay", "result", "finding",
                    "source", "pmid", "doi", "direct_evidence_in_lrp6", "establishes_critical_region",
                    "reason", "read_from"]


def load_functional_evidence(cfg) -> pd.DataFrame:
    """Published experiments on the removed region, curated in inputs/region_functional_evidence.csv."""
    path = cfg.inputs("region_functional_evidence.csv")
    if not path.exists():
        LOG.warning("No %s: the experimental-evidence criterion is recorded as not assessed", path.name)
        return pd.DataFrame(columns=EVIDENCE_COLUMNS)
    ev = pd.read_csv(path, comment="#", dtype=str).fillna("")
    missing = set(EVIDENCE_COLUMNS) - set(ev.columns)
    if missing:
        raise ValueError(f"{path.name} is missing columns: {sorted(missing)}")
    for col in ("result", "direct_evidence_in_lrp6", "establishes_critical_region"):
        ev[col] = ev[col].str.strip().str.lower()
    bad = ev[~ev.establishes_critical_region.isin(["yes", "no"])]
    if len(bad):
        raise ValueError(f"{path.name}: establishes_critical_region must be yes or no "
                         f"({', '.join(bad.evidence_id)})")
    return ev


def critical_region_evidence(cfg) -> dict:
    """Apply the Abou Tayoun definition of a critical region to the computed outputs."""
    prof = read_json(cfg.results("deletion_region_profile.json"))
    lost = read_json(cfg.results("deletion_lost_features.json"))
    iface = pd.read_csv(cfg.results("deletion_interface_check.csv"))
    cons_f = cfg.results("deletion_conservation.json")
    cn = read_json(cons_f) if cons_f.exists() else {}
    pack_f = cfg.results("deletion_module_packing.json")
    pack = read_json(pack_f) if pack_f.exists() else {}
    cv_f = cfg.results("clinvar_region_summary.json")
    cv = read_json(cv_f) if cv_f.exists() else {}

    n_plp_missense = int(prof.get("plp_missense_in_region", 0))
    # every non-truncating coding record in the exon when the ClinVar region step has run,
    # otherwise the missense table alone
    n_plp = max(n_plp_missense, int(cv.get("n_plp_non_truncating_in_exon", 0)))
    n_contact = int(iface["residues_within_8A"].sum())
    ev = load_functional_evidence(cfg)
    n_reported = int(len(ev))
    n_abnormal = int((ev.result == "abnormal").sum())
    n_proving = int((ev.establishes_critical_region == "yes").sum())

    criteria = [
        {"criterion": "pathogenic or likely pathogenic non-truncating variants in the region (ClinVar)",
         "met": n_plp > 0, "value": n_plp,
         "basis": ("every missense and in-frame record in the exon, ClinVar queried "
                   f"{cv['queried']}" if cv else "missense variants only (ClinVar region step not run)")},
        {"criterion": "experimental evidence proving a critical role of the domain",
         "met": n_proving > 0, "value": n_proving,
         "studies_reported": n_reported, "studies_with_abnormal_result": n_abnormal,
         "basis": "inputs/region_functional_evidence.csv"},
        {"criterion": "additional check of this study, not part of the ClinGen definition: removed residues "
                      "within 8 angstroms of a binding partner in an experimental structure",
         "met": n_contact > 0, "value": n_contact},
    ]
    studies = [{k: r[k] for k in ("evidence_id", "level", "protein", "subject", "assay", "result",
                                  "finding", "source", "pmid", "doi", "direct_evidence_in_lrp6",
                                  "establishes_critical_region", "reason", "read_from")}
               for r in ev.to_dict("records")]
    context = []
    for d in lost["domains_overlapping"]:
        if d["fraction_removed"] >= 0.9:
            context.append(f"removes the whole annotated {d['name']} domain "
                           f"(UniProt {d['start']}-{d['end']})")
    if lost["disulfides_entirely_lost"]:
        context.append(f"removes {len(lost['disulfides_entirely_lost'])} disulfide bonds and "
                       f"{lost['n_cysteines_removed']} cysteines, leaving no unpaired cysteine")
    if pack:
        context.append(f"packs against propeller 1 ({pack['buried_surface_area_a2']:.0f} A2 buried, "
                       f"{pack['contacting_residues_in_rest']} residues contacted)")
    context.append(f"AlphaFold pLDDT {prof['mean_plddt_region']} against {prof['mean_plddt_rest_ectodomain']} "
                   "for the rest of the ectodomain")
    if cn:
        context.append(f"phyloP {cn['mean_phylop_region']} against {cn['mean_phylop_rest_ectodomain']} for "
                       f"the rest of the ectodomain (p = {cn['mannwhitney_p']:.2f}); LRP5 identity "
                       f"{cn.get('lrp5_identity_percent', 'na')}%")
    return {"is_critical": any(c["met"] for c in criteria), "criteria": criteria,
            "experimental_evidence": studies, "clinvar_region": cv,
            "structural_context_not_used": context}


def sensitivity_scenarios(cons: dict, site: dict, rna: bool, strength: str, pm2: str, total: int) -> list:
    """The classification under each PVS1 and PM2 strength a reader could argue for.

    PVS1: as called; one step lower, to allow for wild-type transcript from the variant
    allele that an end-point RNA assay cannot exclude; and the strength the decision tree
    gives if the removed region is taken as critical. PM2: supporting (ClinGen SVI 2020)
    and moderate (the 2015 standard). Other counted criteria are kept as they are.
    """
    other = total - POINTS.get(strength, 0) - POINTS[pm2]
    pvs1_opts = [(strength, "as called")]
    if strength in STRENGTH_ORDER and STRENGTH_ORDER.index(strength) > 0:
        pvs1_opts.append((STRENGTH_ORDER[STRENGTH_ORDER.index(strength) - 1], "one step lower"))
    if_critical, _ = pvs1_splice(cons["in_frame"], True, cons["percent_of_protein_lost"] / 100,
                                 rna_confirmed=rna,
                                 exon_lof_common=bool(site.get("exon_lof_common", False)) if site else False)
    if if_critical in POINTS and if_critical != strength:
        pvs1_opts.append((if_critical, "if the region is taken as critical"))
    out = []
    for s, why in pvs1_opts:
        for m in ("supporting", "moderate"):
            pts = POINTS[s] + POINTS[m] + other
            out.append({"label": f"PVS1 {s} ({why}), PM2 {m}", "pvs1": s, "pvs1_basis": why, "pm2": m,
                        "points": pts, "classification": verdict(pts),
                        "is_the_call": s == strength and m == pm2})
    return out


def classify(cfg, family: dict | None = None) -> dict:
    """Build the evidence table and the final classification."""
    cons = read_json(cfg.results("deletion_consequence.json"))
    prof = read_json(cfg.results("deletion_region_profile.json"))
    site_f = cfg.results("variant_site_gnomad.json")
    site = read_json(site_f) if site_f.exists() else {}
    crit = critical_region_evidence(cfg)
    family = family or {}
    sv = cfg["splice_variant"]

    rna = bool(sv.get("rna_confirmed", True))
    strength, why = pvs1_splice(cons["in_frame"], crit["is_critical"],
                                cons["percent_of_protein_lost"] / 100, rna_confirmed=rna,
                                exon_lof_common=bool(site.get("exon_lof_common", False)))
    n_lof_obs = (site.get("exon_lof_observed_count",
                          sum(1 for v in site.get("exon_lof_variants", []) if v.get("ac", 0) > 0))
                 if site else 0)
    exon_note = (f" gnomAD lists {site['exon_lof_count']} predicted loss-of-function variants in exon "
                 f"{site['skipped_exon']}, {n_lof_obs} of them with an allele count above zero, none above "
                 f"allele frequency {site['exon_lof_max_af']:.1e}, and exon 5 is part of the MANE Select "
                 "transcript.") if site else ""
    rows = [{
        "code": "PVS1 (RNA)" if rna else "PVS1", "strength": strength, "points": POINTS.get(strength, 0),
        "evidence": ("Canonical splice acceptor (c.845-1G>A). " +
                     ("RNA analysis shows skipping " if rna else "Predicted skipping ") +
                     f"of exon 5 ({cons['coding_nt_removed']} nt), an in-frame deletion of "
                     f"{cons['n_residues_lost']} residues, {cons['hgvs_p']}, "
                     f"{cons['percent_of_protein_lost']}% of the protein." + exon_note),
        "reasoning": why,
    }]

    pm2 = sv.get("pm2_strength", "supporting")
    if site and not site.get("present_in_gnomad", True):
        cov = site["coverage"]
        ev = (f"Absent from gnomAD v4 exomes and genomes. Mean depth at the site "
              f"{cov['exome']['mean_depth']}x in exomes ({cov['exome']['fraction_over_20x']:.0%} of samples "
              f"above 20x) and {cov['genome']['mean_depth']}x in genomes "
              f"({cov['genome']['fraction_over_20x']:.0%} above 20x).")
    else:
        ev = "gnomAD site check not available"
    pm2_why = ("Applied at supporting, as recommended by ClinGen SVI (2020)." if pm2 == "supporting" else
               f"Applied at {pm2}; ClinGen SVI (2020) recommends supporting.")
    rows.append({"code": "PM2", "strength": pm2, "points": POINTS[pm2], "evidence": ev,
                 "reasoning": pm2_why})

    n_aff = int(family.get("affected_carriers", 0) or 0)
    n_un = int(family.get("unaffected_carriers", 0) or 0)
    n_mei = int(family.get("informative_meioses", 0) or 0)
    if n_aff >= 2:
        st = "supporting" if n_mei < 4 else ("moderate" if n_mei < 6 else "strong")
        rows.append({"code": "PP1", "strength": st, "points": POINTS[st],
                     "evidence": f"{n_aff} affected carriers, {n_mei} informative meioses.",
                     "reasoning": "Co-segregation with disease."})
    studies = crit["experimental_evidence"]
    study_list = "; ".join(f"{e['evidence_id']} {e['subject']} ({e['protein']}; {e['source']}; "
                           f"result {e['result']}; proves a critical role: {e['establishes_critical_region']})"
                           for e in studies)
    crit_ev = "; ".join(f"{c['criterion']}: {c['value']}" for c in crit["criteria"])
    if studies:
        crit_ev += f". Published experiments bearing on the region: {len(studies)}. {study_list}"
    if crit["is_critical"]:
        crit_why = ("The region meets the Abou Tayoun et al. definition of a critical region, so the "
                    "in-frame branch gives PVS1 at strong.")
    else:
        crit_why = ("Abou Tayoun et al. define a critical region by non-truncating pathogenic variants in "
                    "the region or experimental evidence proving a critical role of the domain. ClinVar "
                    "holds no pathogenic non-truncating variant in residues 282-325"
                    + (f", and none of the {len(studies)} published experiments that bear on the module is "
                       "judged to prove a critical role" if studies else
                       ", and no experiment on the region is recorded")
                    + ". The sensitivity scenarios give the classification if the region is taken as "
                      "critical. Structural features are reported as context and do not raise PVS1.")
    not_applied = [
        ("PVS1 critical-region branch", "met" if crit["is_critical"] else "not met", crit_ev, crit_why),
        ("PM1", "not met",
         f"{prof['plp_missense_in_region']} ClinVar pathogenic or likely pathogenic missense variants among "
         f"{prof['missense_variants_in_region']} missense variants in the region.",
         "PM1 needs a mutational hot spot or a well-established functional domain without benign "
         "variation; no pathogenic missense variant has been reported in the module."),
        ("PM4", "not applied", "In-frame deletion of 44 residues.",
         "Not combined with PVS1 at any strength (Abou Tayoun et al. 2018)."),
        ("PS3", "not applied", "No functional assay of this variant or of a receptor lacking the module.",
         "An RNA result is captured by PVS1 (RNA) and not counted again (Walker et al. 2023). "
         "Experiments on other variants in the module are recorded under the critical-region branch."),
        ("PP3", "not applied", "Canonical splice-site variant.",
         "Not combined with PVS1 for a canonical splice-site variant (Abou Tayoun et al. 2018)."),
        ("PS2 / PM6", "not applied", "Inherited from the father.", "The variant is not de novo."),
        ("PP4", "not applied", "Non-syndromic tooth agenesis (hypodontia).",
         "ClinGen guidance couples PP4 to co-segregation evidence, which this family does not "
         "provide, and scales it to the share of cases that the gene explains, which is low for "
         "tooth agenesis (WNT10A, PAX9, MSX1, AXIN2, EDA and others) (Biesecker et al. 2024)."),
    ]
    if n_aff < 2:
        not_applied.append(("PP1", "not applied",
                            f"{n_aff} affected carrier and {n_un} unaffected carrier in the family.",
                            "Co-segregation needs more than one affected carrier."))
    not_applied.append(("BS2", "not applied", f"{n_un} unaffected adult carrier (the father).",
                        "BS2 assumes full penetrance. Reduced penetrance is reported for LRP6-related "
                        "tooth agenesis, so one unaffected carrier is not counted against the variant."))
    anc = family.get("affected_noncarriers")
    if anc is None:
        not_applied.append(("BS4", "not assessed",
                            "No affected relative other than the proband. The sister is reported as "
                            "unaffected and has not been genotyped.",
                            "BS4 needs an affected relative who lacks the variant."))
    elif int(anc) == 0:
        not_applied.append(("BS4", "not applied", "No affected relative lacks the variant.",
                            "No evidence of non-segregation."))
    else:
        rows.append({"code": "BS4", "strength": "strong", "points": -POINTS["strong"],
                     "evidence": f"{anc} affected relative(s) without the variant.",
                     "reasoning": "Lack of segregation in affected family members."})
    for code, st, ev_, rs in not_applied:
        rows.append({"code": code, "strength": st, "points": 0, "evidence": ev_, "reasoning": rs})

    df = pd.DataFrame(rows)
    counted = df[df.strength.isin(POINTS.keys()) & (df.points != 0)]
    total = int(counted.points.sum())
    alt_pm2 = total - POINTS[pm2] + POINTS["moderate"]
    scenarios = sensitivity_scenarios(cons, site, rna, strength, pm2, total)
    not_vus = [x for x in scenarios if x["classification"] != verdict(total)]
    out = {
        "variant": cons["hgvs_c_variant"], "protein": cons["hgvs_p"],
        "critical_region": crit["is_critical"], "critical_region_criteria": crit["criteria"],
        "structural_context_not_used": crit["structural_context_not_used"],
        "pvs1_strength": strength,
        "codes": [f"{r.code.split(' ')[0]}_{r.strength}" for r in counted.itertuples()],
        "total_points": total, "classification": verdict(total),
        "sensitivity_pm2_moderate": {"total_points": alt_pm2, "classification": verdict(alt_pm2)},
        "sensitivity_scenarios": scenarios,
        "sensitivity_summary": {
            "n_scenarios": len(scenarios),
            "n_same_classification_as_call": len(scenarios) - len(not_vus),
            "points_min": min(x["points"] for x in scenarios),
            "points_max": max(x["points"] for x in scenarios),
            "scenarios_with_another_classification": not_vus,
        },
        "experimental_evidence_on_region": studies,
        "clinvar_region": {k: crit["clinvar_region"].get(k) for k in (
            "queried", "query", "n_records_in_exon", "n_missense_in_exon", "n_inframe_indel_in_exon",
            "n_plp_non_truncating_in_exon", "n_plp_truncating_in_exon",
            "n_other_plp_at_canonical_splice_sites", "variant_record")} if crit["clinvar_region"] else None,
        "exon_lof_listed_in_gnomad": site.get("exon_lof_count") if site else None,
        "exon_lof_observed_in_gnomad": n_lof_obs if site else None,
        "points_needed_for_likely_pathogenic": max(0, 6 - total),
    }
    df.to_csv(cfg.results("acmg_evidence.csv"), index=False)
    write_json(out, cfg.results("acmg_classification.json"))
    LOG.info("ACMG: %s (%d points) -> %s", " + ".join(out["codes"]), total, out["classification"])
    LOG.info("Sensitivity: with PM2 at moderate the total would be %d -> %s", alt_pm2, verdict(alt_pm2))
    for x in scenarios:
        LOG.info("Scenario %-58s %d points -> %s", x["label"], x["points"], x["classification"])
    return out
