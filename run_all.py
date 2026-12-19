#!/usr/bin/env python3
"""Analysis for the LRP6 c.845-1G>A paper, in one script.

    python run_all.py                    # every stage
    python run_all.py --skip-download    # reuse data/raw
    python run_all.py --stage acmg       # one stage
    python run_all.py --quick            # very short MD, to test the setup

Stages: check, download, variants, features, deletion, site, clinvar_region, md,
reanalyse, mdstats, acmg, figures, report. Settings are in config.yaml. The MD stage uses a
GPU through OpenMM when one is available; on CPU it takes many hours.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

# Needed by every stage.
CORE = ["numpy", "pandas", "scipy", "Bio", "requests", "yaml", "matplotlib", "gemmi"]
# Needed only by the molecular dynamics stage; everything else runs without them.
MD_ONLY = ["openmm", "pdbfixer", "mdtraj"]
REQUIRED = CORE + MD_ONLY
STAGES = ["check", "download", "variants", "features", "deletion", "site", "clinvar_region", "md",
          "reanalyse", "mdstats", "acmg", "figures", "report"]


# ---------------------------------------------------------------- environment

def _missing(names):
    return [m for m in names if importlib.util.find_spec(m) is None]


def check_environment(auto_install: bool = False) -> bool:
    print("=" * 70)
    print("ENVIRONMENT")
    print("=" * 70)
    print(f"  python   {sys.version.split()[0]}  ({sys.executable})")
    print("  core (every stage):")
    for m in CORE:
        print(f"    {'[ok]  ' if importlib.util.find_spec(m) else '[MISS]'} {m}")
    print("  molecular dynamics stage only:")
    for m in MD_ONLY:
        print(f"    {'[ok]  ' if importlib.util.find_spec(m) else '[MISS]'} {m}")
    pkg = {"Bio": "biopython", "yaml": "pyyaml"}
    if auto_install and _missing(REQUIRED):
        todo = _missing(REQUIRED)
        print(f"\n  installing: {', '.join(todo)}")
        subprocess.run([sys.executable, "-m", "pip", "install", "-q",
                        *[pkg.get(m, m) for m in todo]], check=False)
    core_missing, md_missing = _missing(CORE), _missing(MD_ONLY)
    if core_missing:
        print(f"\n  CANNOT RUN: missing {', '.join(core_missing)}")
        print("  Smallest fix:")
        print(f"    pip install {' '.join(pkg.get(m, m) for m in core_missing)}")
        print("  Or build the full environment:")
        print("    conda env create -f environment.yml && conda activate lrp6")
        print("  If conda reported 'No space left on device', put its packages and")
        print("  environments on a disk with room first:")
        print("    df -h ~ .")
        print("    conda clean --all -y")
        print("    conda config --add pkgs_dirs <big-disk>/conda/pkgs")
        print("    conda env create -f environment.yml -p <big-disk>/conda/envs/lrp6")
        return False
    if md_missing:
        print(f"\n  NOTE: {', '.join(md_missing)} are missing, so the 'md' stage will be")
        print("  skipped. Every other stage runs and all figures except Figure 7 are")
        print(f"  produced. To add them later:  pip install {' '.join(md_missing)}")
    try:
        if md_missing:
            raise ImportError("openmm not installed")
        import openmm as mm
        names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
        gpu = [n for n in names if n in ("CUDA", "OpenCL", "HIP")]
        print(f"\n  OpenMM platforms: {', '.join(names)}")
        print(f"  GPU available   : {'yes, ' + gpu[0] if gpu else 'NO - the MD stage will be very slow'}")
    except Exception as err:                                          # noqa: BLE001
        print(f"  OpenMM check failed: {err}")
    print(f"  PyMOL           : {'found' if shutil.which('pymol') else 'not found (matplotlib render used)'}")
    print()
    return True


# ---------------------------------------------------------------- report

def write_report(cfg) -> Path:
    """Every number the paper quotes, read back from the output files."""
    def load(name):
        p = cfg.results(name)
        return json.loads(p.read_text()) if p.exists() else {}

    cons, lost = load("deletion_consequence.json"), load("deletion_lost_features.json")
    prof, pack = load("deletion_region_profile.json"), load("deletion_module_packing.json")
    conv, acmg_c = load("deletion_conservation.json"), load("acmg_classification.json")
    import pandas as pd
    iface = (pd.read_csv(cfg.results("deletion_interface_check.csv"))
             if cfg.results("deletion_interface_check.csv").exists() else pd.DataFrame())

    L = ["# LRP6 c.845-1G>A: run report", "",
         f"Generated {time.strftime('%Y-%m-%d %H:%M')} from this run's output files.", "",
         "## 1. Molecular consequence", ""]
    if cons:
        L += [f"- Variant: {cons['hgvs_c_variant']}",
              f"- Exon {cons['skipped_exon']} skipped, {cons['coding_nt_removed']} nt, "
              f"in frame: {cons['in_frame']}",
              f"- Protein: **{cons['hgvs_p']}**  ({cons['n_residues_lost']} residues, "
              f"{cons['percent_of_protein_lost']}% of the protein)",
              f"- Residues removed: {cons['residues_removed'][0]} to {cons['residues_removed'][-1]}",
              f"- Junction residue: {cons['junction_residue']}",
              f"- Premature stop: {cons['premature_stop']}; NMD predicted: {cons['nmd_predicted']}", ""]
    L += ["## 2. What the deletion removes", ""]
    if lost:
        for d in lost["domains_overlapping"]:
            L.append(f"- {d['type']} **{d['name']}** (UniProt {d['start']}-{d['end']}): "
                     f"{d['fraction_removed']:.0%} removed")
        L += [f"- Disulfide bonds lost: {len(lost['disulfides_entirely_lost'])} "
              f"({', '.join(f'{a}-{b}' for a, b in lost['disulfides_entirely_lost'])})",
              f"- Cysteines removed: {lost['n_cysteines_removed']}",
              f"- Unpaired cysteines left behind: {lost['orphan_cysteines'] or 'none'}",
              f"- Annotated glycosylation sites inside the block: {lost['glyco_sites_removed'] or 'none'}",
              "- N-glycosylation motifs lost at the junction: " + (", ".join(
                  f"Asn{g['asn']} ({g['motif_wild_type']} to {g['motif_variant']}; "
                  f"{'annotated site, UniProt evidence ' + g['uniprot_evidence'] if g['annotated_site'] else 'not annotated'})"
                  for g in lost["glyco_motifs_lost_at_junction"]) or "none"),
              f"- Sequence removed: `{lost['sequence_removed']}`", ""]
    site, mdst = load("variant_site_gnomad.json"), load("deletion_md_stats.json")
    L += ["## 3. Binding partners", ""]
    if len(iface):
        L += ["| Partner | structures | resolving the block | closest approach (A) | residues within 8 A |",
              "|---|---|---|---|---|"]
        for r in iface.itertuples():
            ca = f"{r.closest_approach_a:.1f}" if r.closest_approach_a == r.closest_approach_a else "not resolved"
            L.append(f"| {r.partner} | {r.structures} | {r.structures_resolving_region} | {ca} | "
                     f"{r.residues_within_8A} |")
        L += ["", "Partners that appear only in structures that do not model the block could not be "
                  "assessed.", ""]
    L += ["## 4. The deleted block against the rest of the ectodomain", ""]
    if prof:
        L += [f"- AlphaFold pLDDT: {prof['mean_plddt_region']} (all {prof['n_residues_region']} block residues) "
              f"against {prof['mean_plddt_rest_ectodomain']} ({prof['n_residues_rest_ectodomain']} residues)",
              f"- Burial (1 - RSA): {prof['mean_buried_region']} against {prof['mean_buried_rest_ectodomain']}",
              f"- {prof['missense_variants_in_region']} missense variants in the block, highest gnomAD AF "
              f"{prof['max_gnomad_af_in_region']:.1e}; ClinVar {prof['clinvar_in_region']}; "
              f"P/LP: {prof['plp_missense_in_region']}"]
    if conv:
        L += [f"- phyloP, mean per residue: {conv['mean_phylop_region']} ({conv['n_positions_region']} "
              f"residues) against {conv['mean_phylop_rest_ectodomain']} ({conv['n_positions_rest']} "
              f"residues), p = {conv['mannwhitney_p']:.2f}. Each residue takes the mean over the "
              "nucleotides of its codon at which a missense change is possible (dbNSFP).",
              f"- LRP5 identity over the module: {conv.get('lrp5_identity_percent', 'na')}%"]
    if pack:
        L += [f"- Packing: {pack['heavy_atom_contacts_within_4.5A']} heavy-atom contacts with "
              f"{pack['contacting_residues_in_rest']} propeller residues, {pack['buried_surface_area_a2']:.0f} A2 "
              f"buried ({pack['fraction_of_module_surface_buried']:.0%} of the module surface)"]
    L += ["", "## 5. gnomAD at the variant site", ""]
    if site:
        cov = site["coverage"]
        L += [f"- {site['gnomad_id']} present in gnomAD: {site['present_in_gnomad']}",
              f"- Depth: exomes {cov['exome']['mean_depth']}x ({cov['exome']['fraction_over_20x']:.0%} >20x), "
              f"genomes {cov['genome']['mean_depth']}x ({cov['genome']['fraction_over_20x']:.0%} >20x)",
              f"- {site['variants_within_window']} variants within {site['window_bp']} bp, exome AN "
              f"{site['exome_an_min_within_window']:,} to {site['exome_an_max_within_window']:,}",
              f"- Exon {site['skipped_exon']} pLoF listed in gnomAD: {site['exon_lof_count']}, of which "
              f"{site.get('exon_lof_observed_count', sum(1 for v in site['exon_lof_variants'] if v['ac'] > 0))} "
              f"have an allele count above zero; max AF {site['exon_lof_max_af']:.1e}", ""]
    cvr = load("clinvar_region_summary.json")
    L += ["## 5b. ClinVar in the skipped exon", ""]
    if cvr:
        vr = cvr.get("variant_record") or {}
        L += [f"- Query `{cvr['query']}`, run {cvr['queried']}: {cvr['n_records']} records, "
              f"{cvr['n_records_in_exon']} in the exon",
              f"- In the exon: {cvr['n_missense_in_exon']} missense, {cvr['n_inframe_indel_in_exon']} in-frame "
              f"insertions or deletions; by classification {cvr['in_exon_by_classification']}",
              f"- Pathogenic or likely pathogenic and non-truncating, in the exon: "
              f"**{cvr['n_plp_non_truncating_in_exon']}**",
              f"- Pathogenic or likely pathogenic and truncating, in the exon: {cvr['n_plp_truncating_in_exon']} "
              f"({'; '.join(cvr['plp_truncating_in_exon']) or 'none'})",
              f"- Other pathogenic or likely pathogenic records at the exon's canonical splice sites: "
              f"{cvr['n_other_plp_at_canonical_splice_sites']}"]
        if vr:
            L += [f"- The variant's own record {vr['accession']}: {vr['classification']} "
                  f"({vr['review_status']}), {vr['n_submitters']} submitter: {vr['submitters']}"]
        L += [f"- Papers cited by submitters for records in this window (PubMed IDs): "
              f"{', '.join(cvr['pmids_cited_by_submitters']) or 'none'}", ""]
    else:
        L += ["Not run yet. `python run_all.py --stage clinvar_region`", ""]
    L += ["## 6. Molecular dynamics", ""]
    if mdst:
        L += [f"{mdst['n_replicas']['WT']} and {mdst['n_replicas']['DEL']} replicas of "
              f"{mdst['production_ns']:g} ns; all measures over the {mdst['residues_compared']} shared residues.", "",
              "| metric | wild type | deletion | HL shift (exact CI) | MWU p | SD ratio | Brown-Forsythe p |",
              "|---|---|---|---|---|---|---|"]
        for k, v in mdst["metrics"].items():
            if "shift" not in v:
                L.append(f"| {k} | {v['wt_mean']:.3f} | {v['del_mean']:.3f} | {v.get('note', '')} | | | |")
                continue
            L.append(f"| {k} | {v['wt_mean']:.3f} ± {v['wt_sd']:.3f} | {v['del_mean']:.3f} ± {v['del_sd']:.3f} | "
                     f"{v['shift']:+.3f} ({v['ci_low']:+.3f} to {v['ci_high']:+.3f}, {100 * v['ci_level']:.1f}%) | "
                     f"{v['mannwhitney_p']:.3f} | {v['sd_ratio_del_over_wt']:.2f} | {v['brown_forsythe_p']:.3f} |")
        L += ["", "The deleted model is propeller 1 alone (residues 20-281), compared with propeller 1 plus "
                  "the module (20-324). It does not include the new junction to PE2. Short implicit-solvent "
                  "runs from the folded structure cannot exclude slower destabilisation.", ""]
    else:
        L += ["Not run yet. `python run_all.py --stage md` then `--stage mdstats`", ""]
    L += ["## 7. ACMG/AMP classification", ""]
    if acmg_c:
        L += [f"- Codes: **{' + '.join(acmg_c['codes'])}**",
              f"- Points: {acmg_c['total_points']}",
              f"- **Classification: {acmg_c['classification']}**",
              f"- With PM2 at moderate: {acmg_c['sensitivity_pm2_moderate']['total_points']} points, "
              f"{acmg_c['sensitivity_pm2_moderate']['classification']}", "",
              "Sensitivity scenarios:", "",
              "| PVS1 | basis | PM2 | points | classification |", "|---|---|---|---|---|"]
        L += [f"| {x['pvs1']} | {x['pvs1_basis']} | {x['pm2']} | {x['points']} | "
              f"{x['classification']}{' (the call)' if x['is_the_call'] else ''} |"
              for x in acmg_c.get("sensitivity_scenarios", [])]
        ss = acmg_c.get("sensitivity_summary") or {}
        if ss:
            L += ["", f"{ss['n_same_classification_as_call']} of {ss['n_scenarios']} scenarios give the "
                      f"classification of the call; points range {ss['points_min']} to {ss['points_max']}."]
        L += ["", "Critical-region criteria (Abou Tayoun et al. 2018):", ""]
        L += [f"- {c['criterion']}: {c['value']} ({'met' if c['met'] else 'not met'})"
              + (f"; experiments reported {c['studies_reported']}, with an abnormal result "
                 f"{c['studies_with_abnormal_result']}" if "studies_reported" in c else "")
              for c in acmg_c.get("critical_region_criteria", [])]
        studies = acmg_c.get("experimental_evidence_on_region") or []
        if studies:
            L += ["", "Published experiments bearing on the region (inputs/region_functional_evidence.csv):", ""]
            L += [f"- {e['evidence_id']}: {e['subject']} ({e['protein']}). {e['assay']}. {e['finding']}. "
                  f"{e['source']}, doi:{e['doi']}. Proves a critical role of the domain: "
                  f"{e['establishes_critical_region']}. {e['reason']} Read from: {e['read_from']}."
                  for e in studies]
        L += ["", "Structural context, reported but not used for the call:", ""]
        L += [f"- {x}" for x in acmg_c.get("structural_context_not_used", [])]
    L += ["", "## 8. Files", "",
          "- `results/figures/Figure3_molecular_consequence.*` splicing, domains, disulfides, interfaces",
          "- `results/figures/Figure4_region_evidence.*` the block against the rest of the ectodomain",
          "- `results/figures/Figure5_acmg.*` PVS1 decision path and evidence points",
          "- `results/figures/Figure6_structure.*` the module in the E1E2 crystal structure, shown and hidden",
          "- `results/figures/Figure7_md.*` every replica, shifts with exact intervals",
          "- `results/acmg_evidence.csv` the evidence table, including criteria considered and not applied",
          "- `results/deletion_conservation_per_residue.csv` phyloP for every residue of the ectodomain",
          "- `results/variant_site_gnomad.json`, `results/deletion_*.json` every number above", ""]
    out = cfg.results("RUN_REPORT.md")
    out.write_text("\n".join(L), encoding="utf-8")
    return out


# ---------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=str(HERE / "config.yaml"))
    ap.add_argument("--quick", action="store_true", help="very short MD, to check the run works")
    ap.add_argument("--skip-download", action="store_true", help="reuse data/raw")
    ap.add_argument("--md-replicas", type=int, default=None)
    ap.add_argument("--md-ns", type=float, default=None, help="production nanoseconds per replica")
    ap.add_argument("--stage", choices=STAGES, default=None, help="run one stage only")
    ap.add_argument("--figure", type=int, choices=[3, 4, 5, 6, 7], default=None,
                    help="with --stage figures, draw only this figure")
    ap.add_argument("--install", action="store_true", help="pip install anything missing")
    args = ap.parse_args(argv)

    if not check_environment(auto_install=args.install):
        return 1
    if args.stage == "check":
        return 0

    from lrp6vs import (acmg, deletion, download, features_2d, features_3d,
                        figures_paper, render3d, variants)
    from lrp6vs.config import load_config
    from lrp6vs.protein import load_protein
    from lrp6vs.utils import LOG, setup_logging

    cfg = load_config(args.config)
    if args.quick:
        cfg["md"].update(replicas=1, equilibration_ns=0.002, production_ns=0.01,
                         frame_interval_ps=1.0, minimize_max_iter=100, nonbonded_cutoff_nm=1.2)
    if args.md_replicas:
        cfg["md"]["replicas"] = args.md_replicas
    if args.md_ns:
        cfg["md"]["production_ns"] = args.md_ns
    setup_logging(cfg.results("run_all.log"))
    stages = [args.stage] if args.stage else [s for s in STAGES if s not in ("check", "reanalyse")]
    t0 = time.time()

    def banner(n, name):
        LOG.info("")
        LOG.info("=" * 68)
        LOG.info("STAGE %d/%d  %s", n, len(stages), name.upper())
        LOG.info("=" * 68)

    for n, stage in enumerate(stages, 1):
        if stage == "download":
            if args.skip_download and cfg.raw("uniprot.json").exists():
                LOG.info("Download skipped (data/raw already populated)")
                continue
            banner(n, "download")
            download.download_all(cfg)
        elif stage == "variants":
            banner(n, "variant table")
            variants.build_variant_table(cfg)
        elif stage == "features":
            banner(n, "sequence and structure features")
            info = load_protein(cfg)
            import pandas as pd
            table = pd.read_csv(cfg.processed("variants.csv"))
            features_2d.build_features_2d(cfg, info, table)
            features_3d.build_features_3d(cfg, info, table)
        elif stage == "deletion":
            banner(n, "exon 5 deletion")
            deletion.run(cfg, load_protein(cfg), cfg["splice_variant"]["skipped_exon"])
        elif stage == "reanalyse":
            banner(n, "re-analyse existing trajectories")
            from lrp6vs import deletion_md
            deletion_md.reanalyse(cfg)
        elif stage == "md":
            from lrp6vs import deletion_md
            if _missing(MD_ONLY) and not deletion_md.all_saved(cfg):
                LOG.warning("MD stage skipped: %s not installed", ", ".join(_missing(MD_ONLY)))
                continue
            banner(n, "molecular dynamics")
            deletion_md.run(cfg)
        elif stage == "site":
            banner(n, "gnomAD evidence at the variant site")
            from lrp6vs import site
            site.run(cfg)
        elif stage == "clinvar_region":
            banner(n, "ClinVar records in the skipped exon")
            from lrp6vs import clinvar_region
            clinvar_region.run(cfg)
        elif stage == "mdstats":
            if not cfg.results("deletion_md_runs.csv").exists():
                LOG.warning("MD statistics skipped: no deletion_md_runs.csv yet")
                continue
            banner(n, "MD statistics: intervals and spread")
            from lrp6vs import deletion_md
            deletion_md.stats(cfg)
        elif stage == "acmg":
            banner(n, "ACMG classification")
            acmg.classify(cfg, family=cfg["splice_variant"].get("family"))
        elif stage == "figures":
            banner(n, "figures")
            from lrp6vs import figure6_struct, figures_md
            only = args.figure
            if only == 5:                       # needs only the classification outputs
                figures_paper.figure5(cfg)
                continue
            info = load_protein(cfg)
            if only is None:
                figures_paper.all_figures(cfg, info)
            elif only == 3:
                figures_paper.figure3(cfg, info)
            elif only == 4:
                figures_paper.figure4(cfg, info)
            if only in (None, 6):
                figure6_struct.figure6(cfg, info)
            if only in (None, 7):
                figures_md.figure7(cfg)
        elif stage == "report":
            banner(n, "run report")
            out = write_report(cfg)
            LOG.info("Report written: %s", out)

    LOG.info("")
    LOG.info("Finished in %.1f min. Results in %s", (time.time() - t0) / 60, cfg.path("results"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
