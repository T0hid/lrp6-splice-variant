"""Figure 7: molecular dynamics of propeller 1 with and without the module.

Replica means for each system, the Hodges-Lehmann shift with its exact confidence
interval, and per-residue RMSF.
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import numpy as np                 # noqa: E402

from .figures_paper import BLUE, GREEN, INK2, ORANGE, _ax, _tag   # noqa: E402
from .utils import LOG, read_json                                       # noqa: E402

PANELS = [("rmsd_mean", "RMSD (Å)"), ("rg_mean", "Rg (Å)"), ("rmsf_mean", "mean RMSF (Å)"),
          ("contact_sasa_mean", "exposure of the 22\ncovered residues (Å²)")]


def figure7(cfg):
    f = cfg.results("deletion_md_stats.json")
    if not f.exists():
        LOG.info("Figure 7 skipped: run the mdstats stage first")
        return None
    st = read_json(f)
    summ = read_json(cfg.results("deletion_md_summary.json"))
    per = summ.get("rmsf_per_residue")
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.1, 0.9, 1.0], hspace=0.95, wspace=1.05)
    rng = np.random.default_rng(0)

    # (a) every replica, both systems
    for i, (k, lab) in enumerate(PANELS):
        r = st["metrics"][k]
        ax = fig.add_subplot(gs[0, i]); _ax(ax, None, ylabel=lab)
        if i == 0:
            _tag(fig, ax, "a")
        for x0, vals, col in ((0, r["wt_values"], BLUE), (1, r["del_values"], ORANGE)):
            jit = rng.uniform(-0.12, 0.12, len(vals))
            ax.scatter(np.full(len(vals), x0) + jit, vals, s=16, color=col, lw=0, zorder=3)
            ax.hlines(np.mean(vals), x0 - 0.25, x0 + 0.25, color=col, lw=1.4)
        ax.set_xticks([0, 1], ["WT", "del"], fontsize=7)
        ax.set_xlim(-0.6, 1.6)
        ax.tick_params(axis="y", labelsize=6.5)
        ax.text(0.5, -0.30, f"SD ratio {r['sd_ratio_del_over_wt']:.1f}", transform=ax.transAxes,
                ha="center", fontsize=6.3, color=INK2)

    # (b) shift with exact interval
    b = fig.add_subplot(gs[1, :3])
    _ax(b, "Shift, deletion minus wild type (Hodges-Lehmann, exact CI)", xlabel="Å")
    _tag(fig, b, "b")
    keys = [k for k, _ in PANELS[:3]]
    y = np.arange(len(keys))[::-1]
    for yi, k in zip(y, keys):
        r = st["metrics"][k]
        b.plot([r["ci_low"], r["ci_high"]], [yi, yi], color=ORANGE, lw=2)
        b.plot(r["shift"], yi, "o", color=ORANGE, ms=5)
        b.text(max(r["ci_high"], 0) + 0.03, yi, f"{r['shift']:+.2f} ({r['ci_low']:+.2f} to {r['ci_high']:+.2f})",
               va="center", fontsize=6.5, color=INK2)
    b.axvline(0, color="#999999", lw=0.9)
    b.set_yticks(y, [dict(PANELS)[k].split(" (")[0] for k in keys], fontsize=7)
    b.set_xlim(-0.5, 0.75)
    lvl = st["metrics"]["rmsd_mean"]["ci_level"]
    b.text(0.0, -0.55, f"{100 * lvl:.1f}% intervals, the closest to 95% attainable with "
                       f"{st['n_replicas']['WT']} replicas per system",
           transform=b.transAxes, fontsize=6.3, color=INK2)

    # (c) per-residue RMSF
    if per:
        c = fig.add_subplot(gs[2, :])
        _ax(c, "Per-residue flexibility along beta-propeller 1 (mean of replicas)", xlabel="residue",
            ylabel="RMSF (Å)")
        _tag(fig, c, "c")
        r = np.array(per["residue"])
        c.plot(r, per["WT"], color=BLUE, lw=1.1, label="wild type, residues 20-324")
        c.plot(r, per["DEL"], color=ORANGE, lw=1.1, label="truncated at 281")
        pack = read_json(cfg.results("deletion_module_packing.json"))
        cps = sorted(set(int(x) for x in pack["contact_positions"]))
        runs, lo, prev = [], cps[0], cps[0]
        for x in cps[1:]:
            if x - prev > 2:
                runs.append((lo, prev)); lo = x
            prev = x
        runs.append((lo, prev))
        for lo, hi in runs:
            c.axvspan(lo - 0.8, hi + 0.8, color=GREEN, alpha=0.22, lw=0, zorder=0)
        from matplotlib.patches import Patch
        _band = Patch(facecolor=GREEN, alpha=0.28, edgecolor="none",
                      label="residues the module covered")
        h, l = c.get_legend_handles_labels()
        c.legend(h + [_band], l + ["residues the module covered"],
                 frameon=False, ncol=3, fontsize=6.5, loc="upper left")

    out = cfg.results("figures", "Figure7_md.png")
    fig.savefig(out, bbox_inches="tight", facecolor="white", dpi=200)
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    LOG.info("Figure 7 -> %s", out.name)
    return out
