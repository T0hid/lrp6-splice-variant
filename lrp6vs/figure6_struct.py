"""Figure 6: the EGF-like 1 module in the LRP6 E1E2 crystal structure.

Replaces the earlier matplotlib backbone trace with a PyMOL cartoon render of
PDB 3S94 chain A (Cheng et al. 2011, LRP6 E1E2, residues 20-630), which resolves
the removed block in its native context next to PE2. Falls back to the old
render3d module when PyMOL is not installed.

Panels: (a) wild type with the module in place, (b) the same camera with the
module hidden and the propeller face it covers shown as a surface, (c) the
module alone with its three disulfide bonds.
"""

from __future__ import annotations

import shutil
import subprocess

import numpy as np
from PIL import Image

from .utils import LOG, download_file, read_json

PDB_ID = "3S94"
PDB_URL = "https://files.rcsb.org/download/3S94.pdb"
CHAIN = "A"

SCRIPT = """
load {pdb}, s
remove not chain {chain}
remove not polymer
hide everything
bg_color white
set ray_opaque_background,1
set ray_shadows,0
set antialias,2
set depth_cue,0
set field_of_view,20
set cartoon_fancy_helices,1
set specular,0.12
set ambient,0.22
set direct,0.55
set two_sided_lighting,on
set surface_quality,1
set cartoon_side_chain_helper,1

select prop1, s and resi {p0}-{p1}
select egf1,  s and resi {d0}-{d1}
select pe2,   s and resi {e0}-{e1}
select covered, s and resi {covered}
select cys6, s and (resi {cys})

show cartoon, s
color grey75, prop1
color tv_orange, egf1
color skyblue, pe2
color forest, covered
show sticks, cys6 and sidechain
color yellow, cys6 and elem S
color brightorange, cys6 and elem C

orient s
turn x, -90
zoom s, 3
ray 1800, 1250
png {out_a}, dpi=300

hide everything, egf1
hide sticks
show surface, covered
set transparency, 0.0
ray 1800, 1250
png {out_b}, dpi=300

hide everything
show cartoon, egf1
color tv_orange, egf1
show sticks, cys6 and sidechain
color yellow, cys6 and elem S
color brightorange, cys6 and elem C
orient egf1
turn y, 20
zoom egf1, 2.0
ray 1250, 1250
png {out_c}, dpi=300
"""


def _trim(path, pad=12):
    im = Image.open(path).convert("RGB")
    a = np.asarray(im)
    mask = (a < 245).any(axis=2)
    ys, xs = np.where(mask)
    return im.crop((max(xs.min() - pad, 0), max(ys.min() - pad, 0),
                    min(xs.max() + pad, a.shape[1]), min(ys.max() + pad, a.shape[0])))


def figure6(cfg, info):
    """Render Figure 6. Returns the output path, or None if PyMOL is missing."""
    exe = shutil.which("pymol")
    if not exe:
        LOG.info("Figure 6: PyMOL not found, falling back to the backbone render")
        from . import render3d
        return render3d.run(cfg)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cons = read_json(cfg.results("deletion_consequence.json"))
    pack = read_json(cfg.results("deletion_module_packing.json"))
    # The figure shows the crystal structure, so the contacts drawn and the numbers printed
    # on it come from the packing computed on that structure when it is available. The
    # AlphaFold packing is the fallback.
    exp_f = cfg.results("deletion_module_packing_experimental.json")
    if exp_f.exists():
        ex = read_json(exp_f)["vs_propeller1"]
        pack = {"contacting_residues_in_rest": ex["contacting_residues_in_partner"],
                "heavy_atom_contacts_within_4.5A": ex["heavy_atom_contacts_within_4.5A"],
                "contact_positions": ex["contact_positions"],
                "buried_surface_area_a2": ex["buried_surface_area_a2"],
                "fraction_of_module_surface_buried": ex["fraction_of_module_surface_buried"]}
    lost = read_json(cfg.results("deletion_lost_features.json"))
    res = cons["residues_removed"]
    d0, d1 = min(res), max(res)
    p0, p1 = info.domains["E1"][0] + 1, d0 - 1
    e0, e1 = d1 + 1, 630          # PE2 is 328-628 (UniProt); the crystallised chain ends at 630
    covered = sorted(set(int(x) for x in pack["contact_positions"]))
    pairs = lost.get("disulfides_entirely_lost") or []
    cys = sorted({int(c) for pr in pairs for c in pr}) or sorted(lost.get("cysteines_removed", []))

    pdb = cfg.raw(f"{PDB_ID}.pdb")
    download_file(PDB_URL, pdb, False)

    figs = cfg.results("figures")
    figs.mkdir(parents=True, exist_ok=True)
    tmp = cfg.processed("fig6")
    tmp.mkdir(parents=True, exist_ok=True)
    out = {k: tmp / f"f6_{k}.png" for k in "abc"}

    script = SCRIPT.format(
        pdb=pdb, chain=CHAIN, p0=p0, p1=p1, d0=d0, d1=d1, e0=e0, e1=e1,
        covered="+".join(str(x) for x in covered),
        cys="+".join(str(x) for x in cys),
        out_a=out["a"], out_b=out["b"], out_c=out["c"])
    sfile = cfg.processed("figure6.pml")
    sfile.write_text(script)
    subprocess.run([exe, "-cq", str(sfile)], check=True, capture_output=True, timeout=1800)

    A, B, C = (_trim(out[k]) for k in "abc")
    INK, INK2 = "#1a1a1a", "#555555"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
    fig = plt.figure(figsize=(7.2, 4.9))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.48, 0.72], hspace=0.30, wspace=0.05,
                          left=0.015, right=0.985, top=0.90, bottom=0.04)

    def panel(ax, im, title, tag):
        ax.imshow(im); ax.axis("off"); ax.set_anchor("N")
        ax.set_title(title, fontsize=8.0, color=INK, fontweight="bold", pad=14,
                     loc="left", x=0.035)
        ax.text(-0.02, 1.20, tag, transform=ax.transAxes, fontsize=11,
                fontweight="bold", color=INK, ha="left", va="top")

    panel(fig.add_subplot(gs[0, 0]), A, "Wild type", "a")
    # panel b is the wild-type structure with the module not drawn, not a model of the variant
    panel(fig.add_subplot(gs[0, 1]), B, "Wild type with EGF-like 1 hidden", "b")
    panel(fig.add_subplot(gs[1, 0]), C, "EGF-like 1 and its three disulfide bonds", "c")

    axt = fig.add_subplot(gs[1, 1]); axt.axis("off")
    bonds = ", ".join(f"Cys{a}–Cys{b}" for a, b in pairs) if pairs else ""
    rows = [
        ("β-propeller 1", "grey", f"residues {p0}–{p1}"),
        ("EGF-like 1 module", "#ff8000", f"residues {d0}–{d1}, removed by the variant"),
        ("propeller face it covers", "#228b22",
         f"{pack['contacting_residues_in_rest']} residues, "
         f"{pack['heavy_atom_contacts_within_4.5A']} heavy-atom contacts"),
        ("PE2 and flanking residues", "#6ca6dc", f"residues {e0}–{e1}, to the end of the chain"),
        ("disulfide bonds", "#e6c200", bonds),
    ]
    y = 0.95
    for name, col, desc in rows:
        axt.add_patch(plt.Rectangle((0.015, y - 0.038), 0.045, 0.034, color=col,
                                    transform=axt.transAxes, clip_on=False))
        axt.text(0.075, y - 0.021, name, transform=axt.transAxes, fontsize=7.6,
                 color=INK, va="center", fontweight="bold")
        axt.text(0.075, y - 0.068, desc, transform=axt.transAxes, fontsize=7.0,
                 color=INK2, va="center")
        y -= 0.121

    axt.text(0.015, y - 0.01,
             f"The module buries {pack['buried_surface_area_a2']:.0f} Å², "
             f"{pack['fraction_of_module_surface_buried']:.1%} of its own surface, against\n"
             "the propeller. All six cysteines are removed together, so no unpaired\n"
             f"cysteine is left behind. Removing it joins residue {d0 - 1} directly to\n"
             f"Gly{d1 + 1}, deleting a {cons['n_residues_lost']}-residue spacer from between two\n"
             "domains that pack across a conserved inter-pair interface.",
             transform=axt.transAxes, fontsize=7.0, color=INK, va="top", linespacing=1.5)

    fig.text(0.5, 0.005,
             f"Crystal structure of the LRP6 E1E2 fragment, PDB {PDB_ID} chain {CHAIN}; "
             "same camera in a and b.",
             ha="center", fontsize=6.8, color=INK2, style="italic")

    dest = figs / "Figure6_structure.png"
    fig.savefig(dest, dpi=300, facecolor="white", bbox_inches="tight")
    fig.savefig(dest.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    plt.close(fig)
    LOG.info("Figure 6 (PyMOL, %s) -> %s", PDB_ID, dest.name)
    return dest
