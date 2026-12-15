"""Figures 3 to 5, read from the results and processed folders.

Figure 3  Molecular consequence of exon 5 skipping
Figure 4  The removed block against the rest of the ectodomain
Figure 5  ACMG/AMP evidence and classification
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt          # noqa: E402
import numpy as np                        # noqa: E402
import pandas as pd                       # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402

from .utils import LOG, read_json         # noqa: E402

BLUE, ORANGE, GREEN, AMBER = "#257de0", "#f47230", "#00b894", "#f2a600"
PURPLE, RED, GREY = "#6a4ce2", "#ec4647", "#9c9c9c"
INK, INK2, GRID, LIGHT = "#191919", "#666666", "#e7e7e7", "#d9d9d9"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.titlesize": 9,
                     "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "axes.linewidth": 0.8, "figure.dpi": 200})


def _ax(a, title=None, xlabel=None, ylabel=None, grid=True):
    for sp in ("top", "right"):
        a.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        a.spines[sp].set_color("#bbbbbb")
    a.tick_params(colors=INK2, length=3)
    if title:
        a.set_title(title, loc="left", color=INK, fontweight="bold")
    if xlabel:
        a.set_xlabel(xlabel, color=INK2)
    if ylabel:
        a.set_ylabel(ylabel, color=INK2)
    if grid:
        a.grid(color=GRID, linewidth=0.5)
        a.set_axisbelow(True)
    return a


def _tag(fig, ax, letter):
    ax.text(-0.08, 1.12, letter, transform=ax.transAxes, fontsize=11,
            fontweight="bold", va="top", ha="right", color=INK)


# ---------------------------------------------------------------- Figure 3

def figure3(cfg, info):
    cons = read_json(cfg.results("deletion_consequence.json"))
    lost = read_json(cfg.results("deletion_lost_features.json"))
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.05, 0.72, 1.12], hspace=0.50, wspace=0.30)

    # (a) splicing schematic
    a = fig.add_subplot(gs[0, :]); _ax(a, "Canonical acceptor variant causes in-frame skipping of exon 5", grid=False)
    a.set_xlim(0, 10); a.set_ylim(-1.3, 1.5); a.axis("off")
    _tag(fig, a, "a")
    def exon_box(x, w, y, label, color, nt=None):
        a.add_patch(FancyBboxPatch((x, y), w, 0.42, boxstyle="round,pad=0.01,rounding_size=0.04",
                                   fc=color, ec="none"))
        a.text(x + w / 2, y + 0.21, label, ha="center", va="center", fontsize=7,
               color="white", fontweight="bold")
        if nt:
            a.text(x + w / 2, y - 0.14, nt, ha="center", va="top", fontsize=6, color=INK2)
    # wild type
    a.text(0.0, 0.95, "wild type", fontsize=7.5, color=INK, fontweight="bold")
    a.plot([1.5, 8.5], [0.75, 0.75], color=LIGHT, lw=1.2, zorder=0)
    for x, w, lab, col, nt in [(1.5, 1.5, "exon 4", BLUE, "197 nt"), (4.2, 1.3, "exon 5", ORANGE, "132 nt"),
                               (6.9, 1.6, "exon 6", BLUE, "397 nt")]:
        exon_box(x, w, 0.54, lab, col, nt)
    a.annotate("", xy=(4.2, 1.16), xytext=(4.2, 0.99),
               arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.4))
    a.text(4.2, 1.24, "c.845-1G>A", ha="center", fontsize=7, color=RED, fontweight="bold")
    # mutant
    a.text(0.0, -0.35, "mutant", fontsize=7.5, color=INK, fontweight="bold")
    a.plot([1.5, 8.5], [-0.55, -0.55], color=LIGHT, lw=1.2, zorder=0)
    exon_box(1.5, 1.5, -0.76, "exon 4", BLUE)
    exon_box(6.9, 1.6, -0.76, "exon 6", BLUE)
    a.add_patch(Rectangle((4.2, -0.76), 1.3, 0.42, fc="none", ec=GREY, lw=0.9, ls=(0, (2, 2))))
    a.text(4.85, -0.55, "skipped", ha="center", va="center", fontsize=6.5, color=GREY, style="italic")
    a.annotate("", xy=(6.9, -0.9), xytext=(3.0, -0.9),
               arrowprops=dict(arrowstyle="-", color=INK2, lw=1.0,
                               connectionstyle="arc3,rad=-0.35"))
    a.text(4.95, -1.18, f"132 nt removed, frame preserved  ·  {cons['hgvs_p']}",
           ha="center", fontsize=7, color=INK)

    # (b) domain architecture
    b = fig.add_subplot(gs[1, :]); _ax(b, "The deletion removes one complete structural module", grid=False)
    _tag(fig, b, "b")
    L = len(info.sequence)
    b.set_xlim(-20, L + 20); b.set_ylim(-1.05, 0.42); b.axis("off")
    b.add_patch(Rectangle((1, 0.08), L, 0.16, fc=LIGHT, ec="none"))
    palette = {"E": BLUE, "LA": GREEN, "TM": PURPLE, "CYTO": AMBER, "SP": GREY}
    for name, (s, e) in info.domains.items():
        col = palette.get(name[0] if name.startswith("E") and name != "" else name, GREY)
        col = palette["E"] if name.startswith("E") and name[1:].isdigit() else palette.get(name, GREY)
        b.add_patch(Rectangle((s, 0.02), e - s, 0.28, fc=col, ec="white", lw=0.6))
        if e - s > 60:
            shown = f"P{name}" if (name.startswith("E") and name[1:].isdigit()) else name
            b.text((s + e) / 2, 0.16, shown, ha="center", va="center", fontsize=6.5,
                   color="white", fontweight="bold")
    d0, d1 = cons["residues_removed"][0], cons["residues_removed"][-1]
    b.add_patch(Rectangle((d0, -0.02), d1 - d0, 0.36, fc="none", ec=RED, lw=1.6))
    b.annotate(f"exon 5, {d0}-{d1}\nEGF-like 1", xy=((d0 + d1) / 2, -0.03), xytext=(d1 + 210, -0.58),
               ha="center", fontsize=7, color=RED, fontweight="bold",
               arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.2,
                               connectionstyle="arc3,rad=0.25"))
    for x in (1, 800, 1200, L):
        b.text(x, -0.12, str(x), ha="center", fontsize=6, color=INK2)
    b.text(L / 2, -0.95, "LRP6, 1613 aa", ha="center", fontsize=7, color=INK2)

    # (c) disulfide ladder
    c = fig.add_subplot(gs[2, 0]); _ax(c, "Three disulfide bonds are lost", grid=False)
    _tag(fig, c, "c")
    res = cons["residues_removed"]
    c.set_xlim(res[0] - 2, res[-1] + 2); c.set_ylim(-1.0, 1.35); c.axis("off")
    c.plot([res[0], res[-1]], [0, 0], color=ORANGE, lw=3, solid_capstyle="round")
    cys = lost["cysteines_removed"]
    for p in cys:
        c.plot([p], [0], "o", ms=5, color="#b45309", zorder=3)
        c.text(p, -0.22, str(p), ha="center", va="top", fontsize=5.5, color=INK2, rotation=90)
    for k, (i, j) in enumerate(lost["disulfides_entirely_lost"]):
        h = 0.42 + 0.3 * k
        xs = np.linspace(i, j, 60)
        c.plot(xs, h * np.sin(np.pi * (xs - i) / (j - i)), color=AMBER, lw=1.3)
        c.text((i + j) / 2, h * 1.02 + 0.04, f"{i}-{j}", ha="center", fontsize=6, color="#92400e")
    c.text((res[0] + res[-1]) / 2, -0.78,
           f"{len(cys)} cysteines removed, no unpaired cysteine left behind",
           ha="center", fontsize=6.5, color=INK2)

    # (d) distance to every partner
    d = fig.add_subplot(gs[2, 1])
    _ax(d, "Distance to the nearest binding partner", xlabel="closest approach (Å)")
    _tag(fig, d, "d")
    iface = pd.read_csv(cfg.results("deletion_interface_check.csv"))
    cap = float(cfg["features"]["interface_max_dist_a"])
    unresolved = sorted(iface.loc[~iface.region_resolved.astype(bool), "partner"])
    iface = iface[iface.region_resolved.astype(bool)].copy()
    iface["plot_d"] = iface.closest_approach_a.fillna(cap)
    iface = iface.sort_values("plot_d")
    names = {"SOST": "Sclerostin", "DKK": "DKK1", "WNT": "Wnt", "BINDER": "Antibody", "FZD": "Frizzled",
             "KREMEN": "Kremen1", "AXIN_GSK3": "Axin/GSK3"}
    y = np.arange(len(iface))
    d.barh(y, iface.plot_d, color=[GREY if b_ else BLUE for b_ in iface.beyond_recorded_range.astype(bool)],
           height=0.55)
    d.set_yticks(y, [names.get(p, p) for p in iface.partner])
    d.axvline(8, color=RED, lw=1.1, ls="--")
    d.text(8.3, len(iface) - 0.45, "8 Å contact threshold", fontsize=6, color=RED, ha="left", va="center")
    for yi, val, beyond in zip(y, iface.plot_d, iface.beyond_recorded_range.astype(bool)):
        d.text(val + 0.6, yi, f">{val:.0f}" if beyond else f"{val:.0f}", va="center", fontsize=6.5, color=INK2)
    d.set_xlim(0, cap * 1.25)
    d.set_ylim(-0.6, len(iface) - 0.15)
    note = (f"nearest partner atom {iface.closest_approach_a.min():.1f} Å; "
            f"{len(iface)} of {len(iface) + len(unresolved)} partners assessable"
            + (f"\nnot modelled with the block: {', '.join(names.get(u, u) for u in unresolved)}"
               if unresolved else ""))
    d.text(0.5, -0.40, note,
           transform=d.transAxes, ha="center", fontsize=6.5, color=INK2, style="italic")

    out = cfg.results("figures", "Figure3_molecular_consequence.png")
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    LOG.info("Figure 3 -> %s", out.name)
    return out


# ---------------------------------------------------------------- Figure 4

def figure4(cfg, info):
    prof = read_json(cfg.results("deletion_region_profile.json"))
    cons = read_json(cfg.results("deletion_consequence.json"))
    res = set(cons["residues_removed"])
    f3 = pd.read_csv(cfg.processed("features_3d.csv"))
    v = pd.read_csv(cfg.processed("variants.csv"))
    m = f3.merge(v[["variant", "pos", "clinvar_class", "gnomad_af"]], on="variant").drop_duplicates("pos")
    m = m.sort_values("pos")
    d0, d1 = min(res), max(res)

    pack = read_json(cfg.results("deletion_module_packing.json"))
    cons_sc = read_json(cfg.results("deletion_conservation.json"))
    fig, axes = plt.subplots(3, 2, figsize=(7.2, 7.4))
    fig.subplots_adjust(hspace=0.80, wspace=0.32)

    # (a) pLDDT along the E1-E2 region
    a = axes[0, 0]; _ax(a, "AlphaFold confidence", xlabel="residue", ylabel="pLDDT")
    _tag(fig, a, "a")
    from .features_3d import residue_features
    rf = residue_features(cfg)
    w = rf[(rf.pos >= 20) & (rf.pos <= 600)]
    a.plot(w.pos, w.plddt, color=BLUE, lw=0.9)
    a.axvspan(d0, d1, color=ORANGE, alpha=0.25, lw=0)
    a.axhline(prof["mean_plddt_rest_ectodomain"], color=GREY, lw=0.9, ls=":")
    a.annotate(f"exon 5, mean {prof['mean_plddt_region']}", xy=((d0 + d1) / 2, 99),
               xytext=((d0 + d1) / 2 + 120, 52), fontsize=6.5, color="#b45309", ha="center",
               arrowprops=dict(arrowstyle="-|>", color="#b45309", lw=0.9,
                               connectionstyle="arc3,rad=-0.25"))
    a.text(595, 43, f"rest of ectodomain, mean {prof['mean_plddt_rest_ectodomain']} (dotted)",
           fontsize=6, color=INK2, ha="right", va="bottom")
    a.set_ylim(40, 106)

    # (b) block vs rest of the ectodomain
    b = axes[0, 1]; _ax(b, "Region against the rest of the ectodomain", ylabel="value")
    _tag(fig, b, "b")
    labels = ["pLDDT /100", "buried fraction"]
    reg = [prof["mean_plddt_region"] / 100, prof["mean_buried_region"]]
    whole = [prof["mean_plddt_rest_ectodomain"] / 100, prof["mean_buried_rest_ectodomain"]]
    x = np.arange(len(labels)); wd = 0.36
    b.bar(x - wd / 2, reg, wd - 0.02, color=ORANGE, label=f"exon 5 block (n={prof['n_residues_region']})")
    b.bar(x + wd / 2, whole, wd - 0.02, color=BLUE, label=f"rest of ectodomain (n={prof['n_residues_rest_ectodomain']})")
    for xi, (r, h) in enumerate(zip(reg, whole)):
        b.text(xi - wd / 2, r + 0.015, f"{r:.2f}", ha="center", fontsize=6.5, color=INK2)
        b.text(xi + wd / 2, h + 0.015, f"{h:.2f}", ha="center", fontsize=6.5, color=INK2)
    b.set_xticks(x, labels); b.set_ylim(0, 1.22)
    b.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=2)

    # (c) population variation in the region
    c = axes[1, 0]
    _ax(c, "Missense variation nearby", xlabel="residue", ylabel="gnomAD allele freq.")
    _tag(fig, c, "c")
    vr = v[v.pos.between(d0 - 30, d1 + 30)]
    inside = vr[vr.pos.isin(res)]
    outside = vr[~vr.pos.isin(res)]
    c.scatter(outside.pos, outside.gnomad_af.clip(lower=1e-7), s=9, color=GREY, lw=0, label="flanking")
    c.scatter(inside.pos, inside.gnomad_af.clip(lower=1e-7), s=14, color=ORANGE, lw=0, label="exon 5")
    c.set_yscale("log"); c.axvspan(d0, d1, color=ORANGE, alpha=0.15, lw=0)
    c.axhline(1e-3, color=RED, lw=0.9, ls="--")
    c.text(d0 - 28, 1.15e-3, "AF 1e-3", fontsize=6, color=RED, va="bottom")
    c.set_ylim(top=3e-3)
    c.text(0.5, -0.42, f"orange: the {prof['missense_variants_in_region']} variants in the region, "
                       f"grey: flanking\nnone above AF {prof['max_gnomad_af_in_region']:.0e}",
           transform=c.transAxes, ha="center", fontsize=6.5, color=INK2, style="italic")

    # (d) ClinVar composition
    d = axes[1, 1]; _ax(d, "ClinVar status inside the module", ylabel="variants", grid=True)
    _tag(fig, d, "d")
    comp = prof["clinvar_in_region"]
    order = [("none", "not submitted", GREY), ("VUS", "VUS", AMBER),
             ("conflicting", "conflicting", PURPLE), ("P/LP", "P/LP", RED), ("B/LB", "B/LB", BLUE)]
    labs = [(lab, col, comp[k]) for k, lab, col in order if comp.get(k)]
    d.bar([l for l, _, _ in labs], [n for _, _, n in labs],
          color=[c2 for _, c2, _ in labs], width=0.6)
    for i, (_, _, n) in enumerate(labs):
        d.text(i, n + 0.6, str(n), ha="center", fontsize=7, color=INK2)
    d.set_ylim(0, max(n for _, _, n in labs) * 1.22)
    d.text(0.5, -0.42,
           f"{prof.get('clinvar_submitted_in_region', 0)} of the "
           f"{prof['missense_variants_in_region']} module variants are in ClinVar, none called "
           f"benign or pathogenic\nLRP6 overall: {prof.get('clinvar_submitted_in_protein', 0)} "
           f"ClinVar missense records among {prof.get('missense_variants_in_protein', 0)} missense variants",
           transform=d.transAxes, ha="center", fontsize=6.5, color=INK2, style="italic")

    # (e) how the module packs against the propeller
    e = axes[2, 0]
    _ax(e, "The module packs against the propeller", xlabel="residue of propeller 1 contacted")
    _tag(fig, e, "e")
    cp = pack["contact_positions"]
    e.hist(cp, bins=max(8, len(set(cp)) // 2), color=GREEN, rwidth=0.9)
    e.set_ylabel("contacted residues per bin")
    e.text(0.5, -0.46, f"{pack['heavy_atom_contacts_within_4.5A']} heavy-atom contacts with "
                       f"{pack['contacting_residues_in_rest']} residues;\n"
                       f"{pack['buried_surface_area_a2']:.0f} \u00c5\u00b2 buried "
                       f"({pack['fraction_of_module_surface_buried']:.0%} of the module surface)",
           transform=e.transAxes, ha="center", fontsize=6.5, color=INK2, style="italic")

    # (f) conservation
    f = axes[2, 1]; _ax(f, "Conservation", ylabel="mean phyloP (100-way)")
    _tag(fig, f, "f")
    vals = [cons_sc["mean_phylop_region"], cons_sc["mean_phylop_rest_ectodomain"]]
    f.bar(["exon 5\nblock", "rest of\nectodomain"], vals, color=[ORANGE, BLUE], width=0.55)
    for i, val in enumerate(vals):
        f.text(i, val + 0.12, f"{val:.2f}", ha="center", fontsize=7, color=INK2)
    f.set_ylim(0, max(vals) * 1.30)
    f.axhline(2.0, color=GREY, lw=0.9, ls=":")
    f.text(1.42, 2.12, "phyloP 2", fontsize=6, color=INK2, ha="left", va="bottom")
    f.set_xlim(-0.55, 2.05)
    pv = cons_sc.get("mannwhitney_p")
    note = (f"{cons_sc['n_positions_region']} and {cons_sc['n_positions_rest']} scored positions; "
            f"not more conserved\nthan the rest of the ectodomain (p = {pv:.2f}). "
            f"LRP5 identity {cons_sc.get('lrp5_identity_percent','na')}%")
    f.text(0.5, -0.46, note, transform=f.transAxes, ha="center", fontsize=6.5,
           color=INK2, style="italic")

    out = cfg.results("figures", "Figure4_region_evidence.png")
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    LOG.info("Figure 4 -> %s", out.name)
    return out


# ---------------------------------------------------------------- Figure 5

def figure5(cfg):
    cls = read_json(cfg.results("acmg_classification.json"))
    ev = pd.read_csv(cfg.results("acmg_evidence.csv"))
    site = read_json(cfg.results("variant_site_gnomad.json"))
    cons = read_json(cfg.results("deletion_consequence.json"))
    fig = plt.figure(figsize=(7.2, 4.3))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], wspace=0.40)

    # (a) PVS1 decision path, as the tree is written (Abou Tayoun et al. 2018)
    a = fig.add_subplot(gs[0, 0]); _ax(a, "PVS1 decision path", grid=False)
    _tag(fig, a, "a")
    a.axis("off"); a.set_xlim(0, 10); a.set_ylim(0, 10.6)
    n_plp = next(c["value"] for c in cls["critical_region_criteria"] if "pathogenic" in c["criterion"])
    expt = next(c for c in cls["critical_region_criteria"] if "experimental" in c["criterion"])
    n_lof = cls.get("exon_lof_observed_in_gnomad", site["exon_lof_count"])
    steps = [
        ("Canonical site; exon 5 skipped" + (" (RNA)" if cfg["splice_variant"].get("rna_confirmed", True) else " (predicted)"), "yes"),
        ("Frameshift with NMD?", "no"),
        (f"Critical region shown? (P/LP variants {n_plp}; experiments "
         f"{expt.get('studies_reported', 0)}, proving it {expt['value']})",
         "yes" if cls["critical_region"] else "no"),
        (f"Exon 5 LoF common? (n={n_lof}, max AF {site['exon_lof_max_af']:.0e})",
         "yes" if site.get("exon_lof_common") else "no"),
        (f"Removes >10% of protein? ({cons['percent_of_protein_lost']}%)", "no"),
    ]
    y = 9.9
    for i, (text, ans) in enumerate(steps):
        a.add_patch(FancyBboxPatch((0.2, y - 0.55), 9.0, 0.85,
                                   boxstyle="round,pad=0.05,rounding_size=0.12",
                                   fc="#eef4fd", ec=BLUE, lw=1.0))
        main, _, detail = text.partition(" (")
        if len(detail) > 8:                      # the numbers go on a second, smaller line
            a.text(0.45, y + 0.03, main, fontsize=6.4, color=INK, va="center")
            a.text(0.45, y - 0.31, "(" + detail, fontsize=5.3, color=INK2, va="center")
        else:
            a.text(0.45, y - 0.12, text, fontsize=6.4, color=INK, va="center")
        a.text(9.05, y - 0.12, ans, fontsize=6.4, color=BLUE, va="center", ha="right", fontweight="bold")
        a.annotate("", xy=(4.7, y - 0.92), xytext=(4.7, y - 0.62),
                   arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.0))
        y -= 1.62
    pvs1 = ev[ev.code.str.startswith("PVS1")].iloc[0]
    a.add_patch(FancyBboxPatch((0.2, y - 0.55), 9.0, 0.9, boxstyle="round,pad=0.05,rounding_size=0.12",
                               fc=ORANGE, ec="none"))
    a.text(4.7, y - 0.1, f"{pvs1.code} at {pvs1.strength.upper()} ({int(pvs1.points)} points)",
           ha="center", va="center", fontsize=8, color="white", fontweight="bold")

    # (b) where the call sits on the point scale, then and now
    b = fig.add_subplot(gs[0, 1])
    _ax(b, "Evidence points: earlier assessment and now", xlabel="points", grid=False)
    _tag(fig, b, "b")

    now = int(cls["total_points"])
    # the criteria behind the group's earlier pathogenic assessment are an input
    # (config.yaml, splice_variant.earlier_assessment); the public ClinVar record lists none
    earlier = cfg["splice_variant"].get("earlier_assessment") or {}
    from .acmg import POINTS as _PTS
    cols = {"PVS1": ORANGE, "PM2": BLUE}
    prior = [(f"{code} {st.replace('_', ' ')}", _PTS[st], cols.get(code, GREY)) for code, st in earlier.items()]
    prior_total = sum(p for _, p, _ in prior)
    counted = ev[(ev.points != 0)].sort_values("points", ascending=False)
    nowbars = [(f"{r.code.replace(' (RNA)', '')} {r.strength}", int(r.points),
                cols.get(r.code.split(" ")[0], GREY)) for r in counted.itertuples()]
    scen = [x for x in cls["sensitivity_scenarios"] if not x["is_the_call"]]

    xmax = 13.0
    y_low = -0.62 - 0.36 * len(scen) - 0.02
    b.set_xlim(0, xmax); b.set_ylim(y_low, 1.95); b.set_yticks([])
    for spine in ("left", "right", "top"):
        b.spines[spine].set_visible(False)
    # classification bands
    for lo, hi, col, lab in ((0, 5.999, "#eef0f2", "uncertain significance"),
                             (6, 9.999, "#fdf0dc", "likely pathogenic"),
                             (10, xmax, "#fbe3e1", "pathogenic")):
        b.axvspan(lo, min(hi, xmax), color=col, lw=0, zorder=0)
    b.text(3.0, 1.82, "VUS", fontsize=6.4, color=INK2, ha="center", va="center")
    b.text(8.0, 1.82, "likely path.", fontsize=6.4, color="#a8761d", ha="center", va="center")
    b.text(11.5, 1.82, "path.", fontsize=6.4, color=RED, ha="center", va="center")
    for x in (6, 10):
        b.axvline(x, color="#c9c9c9", lw=0.8, ls="--", zorder=1)

    def stack(y, parts, label, total, bold):
        left = 0.0
        for name, pts, col in parts:
            b.barh(y, pts, left=left, height=0.42, color=col, lw=0.6,
                   edgecolor="white", zorder=3)
            if pts >= 2:
                b.text(left + pts / 2, y, name.split()[0], ha="center", va="center",
                       fontsize=5.9, color="white", fontweight="bold", zorder=4)
            left += pts
        b.text(left + 0.25, y, f"{total}", va="center", fontsize=7.4,
               color=INK, fontweight="bold", zorder=4)
        b.text(0.0, y + 0.40, label, va="bottom", fontsize=6.2,
               color=INK, fontweight="bold" if bold else "normal", zorder=4)

    if prior:
        stack(1.05, prior, "Earlier assessment: " + " + ".join(
            n if n.startswith("PVS1") else n.split()[0] for n, _, _ in prior), prior_total, False)
    stack(0.10, nowbars, "This study", now, True)

    # every sensitivity scenario as a marker on the same scale
    b.text(0.0, -0.30, "sensitivity scenarios", va="center", fontsize=6.4,
           color=INK2, style="italic")
    for k, x in enumerate(scen):
        y = -0.62 - 0.36 * k
        same = x["classification"] == cls["classification"]
        b.plot([x["points"]], [y], marker="D", ms=4.2, color=INK2 if same else "#a8761d", zorder=4)
        b.text(x["points"] + 0.3, y, f"{x['points']}   PVS1 {x['pvs1']}, PM2 {x['pm2']}", va="center",
               fontsize=5.8, color=INK2 if same else "#7a5210",
               fontweight="normal" if same else "bold")
    b.set_xticks([0, 2, 4, 6, 8, 10, 12])
    summ = cls["sensitivity_summary"]
    n_all = summ["n_scenarios"]
    if summ["scenarios_with_another_classification"]:
        o = summ["scenarios_with_another_classification"]
        note = (f"{summ['n_same_classification_as_call']} of {n_all} scenarios: "
                f"{cls['classification'].lower()};\n" +
                "; ".join(f"{x['classification'].lower()} only with PVS1 {x['pvs1']} and PM2 {x['pm2']}"
                          for x in o))
    else:
        note = f"all {n_all} scenarios: {cls['classification'].lower()}"
    b.text(0.5, -0.20, note, transform=b.transAxes, ha="center", va="top", fontsize=6.6,
           color=INK, fontweight="bold")

    out = cfg.results("figures", "Figure5_acmg.png")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    LOG.info("Figure 5 -> %s", out.name)
    return out


def all_figures(cfg, info):
    return [figure3(cfg, info), figure4(cfg, info), figure5(cfg)]
