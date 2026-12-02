"""3D renders of the LRP6 E1 unit, with and without the EGF-like 1 module.

Uses PyMOL when installed, otherwise a matplotlib backbone render. Both read the
models written by the deletion step.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import numpy as np

from .utils import LOG, read_json, require

PYMOL_SCRIPT = """
load {wt}, wt
hide everything
bg_color white
set ray_opaque_background, 1
set cartoon_transparency, 0.0
show cartoon, wt
color grey80, wt
color tv_orange, wt and resi {d0}-{d1}
set cartoon_fancy_helices, 1
set ray_shadows, 0
set antialias, 2
orient wt
turn x, -20
ray 1600, 1300
png {out_wt}, dpi=300
load {dele}, de
hide everything, de
show cartoon, de
color grey80, de
align de, wt
hide everything, wt
ray 1600, 1300
png {out_del}, dpi=300
"""


def render_pymol(cfg, residues) -> list[Path]:
    exe = shutil.which("pymol")
    if not exe:
        return []
    figs = cfg.results("figures")
    figs.mkdir(exist_ok=True)
    out_wt, out_del = figs / "Figure6a_structure_wt.png", figs / "Figure6b_structure_del.png"
    script = PYMOL_SCRIPT.format(
        wt=cfg.processed("structures", "DEL_E1_WT.pdb"),
        dele=cfg.processed("structures", "DEL_E1_del.pdb"),
        d0=min(residues), d1=max(residues), out_wt=out_wt, out_del=out_del)
    sfile = cfg.processed("render.pml")
    sfile.write_text(script)
    try:
        subprocess.run([exe, "-cq", str(sfile)], check=True, capture_output=True, timeout=900)
        LOG.info("PyMOL renders written: %s, %s", out_wt.name, out_del.name)
        return [out_wt, out_del]
    except Exception as err:                                        # noqa: BLE001
        LOG.warning("PyMOL render failed (%s); falling back to matplotlib", err)
        return []


def _backbone(pdb: Path):
    from Bio.PDB import PDBParser
    st = PDBParser(QUIET=True).get_structure("s", str(pdb))
    out = []
    for ch in st[0]:
        for r in ch:
            if "CA" in r:
                out.append((r.id[1], r["CA"].coord))
    return out


def render_matplotlib(cfg, residues) -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    __import__("mpl_toolkits.mplot3d")   # registers the 3d projection
    from scipy.interpolate import splev, splprep

    rset = set(residues)
    wt = _backbone(cfg.processed("structures", "DEL_E1_WT.pdb"))
    de = _backbone(cfg.processed("structures", "DEL_E1_del.pdb"))
    pack = read_json(cfg.results("deletion_module_packing.json"))
    contact = set(pack["contact_positions"])

    fig = plt.figure(figsize=(7.2, 2.7))
    for k, (title, bb, show_mod) in enumerate(
            [("Wild type: residues 20-324 (with EGF-like 1)", wt, True),
             ("Without the module: residues 20-281", de, False)]):
        ax = fig.add_subplot(1, 2, k + 1, projection="3d")
        ids = np.array([r for r, _ in bb])
        xyz = np.array([c for _, c in bb])
        # smooth the backbone so it reads as a ribbon rather than a zigzag
        def draw(mask, color, lw, alpha=1.0):
            idx = np.where(mask)[0]
            if len(idx) < 4:
                return
            runs, cur = [], [idx[0]]
            for a, b in zip(idx, idx[1:]):
                (cur.append(b) if b == a + 1 else (runs.append(cur), cur := [b]))
            runs.append(cur)
            for run in runs:
                if len(run) < 4:
                    continue
                pts = xyz[run].T
                tck, _ = splprep(pts, s=2.0, k=3)
                u = np.linspace(0, 1, len(run) * 4)
                x, y, z = splev(u, tck)
                ax.plot(x, y, z, color=color, lw=lw, alpha=alpha, solid_capstyle="round")
        in_mod = np.isin(ids, list(rset))
        is_contact = np.isin(ids, list(contact))
        draw(~in_mod, "#c7c7c7", 1.6)
        # the covered residues are scattered along the sequence, so mark them as points
        cx = xyz[is_contact & ~in_mod]
        if len(cx):
            ax.scatter(cx[:, 0], cx[:, 1], cx[:, 2], s=26, c="#00b894",
                       depthshade=False, edgecolors="white", linewidths=0.4, zorder=5)
        if show_mod:
            draw(in_mod, "#f47230", 3.2)
        ax.set_title(title, fontsize=8.5, color="#191919", fontweight="bold", pad=-6)
        ax.set_axis_off()
        try:                       # crop the empty margin mplot3d leaves around the box
            ax.set_box_aspect((1, 1, 1), zoom=1.18)
        except TypeError:
            pass
        lim = np.array([xyz.min(0), xyz.max(0)])
        c = lim.mean(0); r = (lim[1] - lim[0]).max() / 2 * 0.92
        ax.set_xlim(c[0] - r, c[0] + r); ax.set_ylim(c[1] - r, c[1] + r); ax.set_zlim(c[2] - r, c[2] + r)
        ax.view_init(elev=18, azim=-62)
    fig.subplots_adjust(left=0, right=1, top=1.04, bottom=0.08, wspace=0)
    fig.text(0.5, 0.03,
             "orange: EGF-like 1 (exon 5)    green: the 22 propeller residues it covers    grey: rest of the propeller",
             ha="center", fontsize=7, color="#666666")
    out = cfg.results("figures", "Figure6_structure.png")
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    LOG.info("Structure render written: %s", out.name)
    return out


def run(cfg) -> list[Path]:
    cons = read_json(require(cfg.results("deletion_consequence.json"), "deletion"))
    residues = cons["residues_removed"]
    made = render_pymol(cfg, residues)
    made.append(render_matplotlib(cfg, residues))
    return made
