"""Molecular dynamics of beta-propeller 1 with and without the EGF-like 1 module.

Two systems, same protocol and seeds:
  WT   residues 20-324, propeller 1 plus EGF-like 1
  DEL  residues 20-281, propeller 1 alone
Every measure is computed over the residues both systems share: backbone RMSD,
radius of gyration, C-alpha RMSF, solvent exposure of the residues the module
covers, and native-contact retention.
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd

from .md import build_model, get_platform, simulate
from .utils import LOG, read_json, require, write_json


def _common_residues(cfg) -> list[int]:
    """Residues present in both models (the propeller)."""
    cons = read_json(require(cfg.results("deletion_consequence.json"), "deletion"))
    removed = set(cons["residues_removed"])
    import gemmi
    st = gemmi.read_structure(str(cfg.processed("structures", "DEL_E1_del.pdb")))
    return sorted({r.seqid.num for ch in st[0] for r in ch} - removed)


def analyse(start_pdb: Path, traj: Path, keep: list[int], contact_res: list[int]) -> dict:
    import mdtraj as md

    ref = md.load(str(start_pdb))
    t = md.load(str(traj), top=str(start_pdb))
    top = ref.topology
    keep_str = " ".join(str(r) for r in keep)
    # all measures use the residues present in both systems
    ca = top.select(f"name CA and resSeq {keep_str}")
    bb = top.select(f"backbone and resSeq {keep_str}")
    heavy = top.select(f"not element H and resSeq {keep_str}")
    if len(ca) == 0:
        return {}
    t.superpose(ref, atom_indices=bb)
    xyz = t.xyz[:, ca, :] * 10.0
    rmsf = np.sqrt(((xyz - xyz.mean(0)) ** 2).sum(-1).mean(0))
    resseq = [top.atom(i).residue.resSeq for i in ca]
    step = max(1, t.n_frames // 60)
    sasa_res = md.shrake_rupley(t[::step], mode="residue") * 100.0
    res_ids = [r.resSeq for r in top.residues]
    idx = [i for i, rid in enumerate(res_ids) if rid in set(contact_res)]
    # native contacts: C-alpha pairs (within 8 A, kept below 9 A) and heavy-atom
    # residue pairs (within 4.5 A, kept below 1.5 x the starting distance)
    pairs = np.array([(a, b) for k, a in enumerate(ca) for b in ca[k + 4:]])
    d0 = md.compute_distances(ref, pairs)[0]
    native = pairs[d0 < 0.8]
    dt = md.compute_distances(t, native) if len(native) else np.zeros((t.n_frames, 0))

    heavy_by_res: dict[int, list[int]] = {}
    for i in heavy:
        heavy_by_res.setdefault(top.atom(i).residue.resSeq, []).append(i)
    order = sorted(heavy_by_res)
    strict_pairs = []
    for k, ri in enumerate(order):
        for rj in order[k + 1:]:
            if rj - ri < 4:
                continue
            ai, aj = heavy_by_res[ri], heavy_by_res[rj]
            if len(ai) * len(aj) > 4000:
                continue
            grid = np.array([(x, y) for x in ai for y in aj])
            if md.compute_distances(ref, grid)[0].min() < 0.45:
                strict_pairs.append(grid)
    if strict_pairs:
        allp = np.vstack(strict_pairs)
        dmin = md.compute_distances(t, allp)
        offs, cur = [], 0
        for grid in strict_pairs:
            offs.append((cur, cur + len(grid)))
            cur += len(grid)
        kept = np.array([(dmin[:, a:b].min(1) < 0.675).mean() for a, b in offs])
        strict_retained, n_strict = float(kept.mean()), int(len(strict_pairs))
    else:
        strict_retained, n_strict = float("nan"), 0
    return {
        "rmsd_mean": float(md.rmsd(t, ref, atom_indices=bb).mean() * 10),
        "rg_mean": float(md.compute_rg(t.atom_slice(heavy)).mean() * 10),
        "n_residues_compared": int(len(ca)),
        "rmsf_mean": float(rmsf.mean()),
        "rmsf_per_residue": {int(r): float(x) for r, x in zip(resseq, rmsf)},
        "contact_sasa_mean": float(sasa_res[:, idx].sum(1).mean()) if idx else float("nan"),
        "native_contacts_retained": float((dt < 0.9).mean()) if len(native) else float("nan"),
        "n_native_contacts": int(len(native)),
        "native_contacts_strict_retained": strict_retained,
        "n_native_contacts_strict": n_strict,
        "n_frames": int(t.n_frames),
    }


def reanalyse(cfg) -> pd.DataFrame:
    """Recompute the metrics from trajectories already on disk."""
    keep = _common_residues(cfg)
    pack = read_json(cfg.results("deletion_module_packing.json"))
    root = cfg.results("deletion_md")
    rows = []
    for d in sorted(root.glob("*/rep*")):
        start_pdb, traj = d / "start.pdb", d / "traj.dcd"
        if not (start_pdb.exists() and traj.exists()):
            continue
        system, rep = d.parent.name, int(d.name.replace("rep", ""))
        m = analyse(start_pdb, traj, keep, pack["contact_positions"])
        old = read_json(d / "metrics.json") if (d / "metrics.json").exists() else {}
        m["seconds"] = old.get("seconds")
        write_json(m, d / "metrics.json")
        LOG.info("  re-analysed %s rep%d (%d residues compared)", system, rep,
                 m.get("n_residues_compared", 0))
        rows.append({"system": system, "replica": rep, **m})
    if not rows:
        LOG.warning("No trajectories found under %s", root)
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df.drop(columns=["rmsf_per_residue"], errors="ignore").to_csv(
        cfg.results("deletion_md_runs.csv"), index=False)
    summarise(cfg, df)
    return df


def all_saved(cfg) -> bool:
    """True when every replica already has its metrics.json."""
    root = cfg.results("deletion_md")
    return all((root / s / f"rep{r}" / "metrics.json").exists()
               for s in ("WT", "DEL") for r in range(int(cfg["md"]["replicas"])))


def run(cfg, replicas=None) -> pd.DataFrame:
    mcfg = dict(cfg["md"])
    mcfg.setdefault("nonbonded_cutoff_nm", 2.0)
    from . import md as md_mod
    md_mod.CUTOFF_NM["value"] = float(mcfg["nonbonded_cutoff_nm"])
    keep = _common_residues(cfg)
    pack = read_json(cfg.results("deletion_module_packing.json"))
    contact_res = pack["contact_positions"]
    reps = list(replicas) if replicas is not None else list(range(int(mcfg["replicas"])))
    platform = None
    LOG.info("Deletion MD: 2 systems x %d replicas, %.1f ns production each",
             len(reps), mcfg["production_ns"])
    root = cfg.results("deletion_md")
    rows = []
    for system, pdb in (("WT", cfg.processed("structures", "DEL_E1_WT.pdb")),
                        ("DEL", cfg.processed("structures", "DEL_E1_del.pdb"))):
        for rep in reps:
            out_dir = root / system / f"rep{rep}"
            mfile = out_dir / "metrics.json"
            if mfile.exists():
                rows.append({"system": system, "replica": rep, **read_json(mfile)})
                continue
            if platform is None:
                platform = get_platform(mcfg.get("platform", "auto"))
                LOG.info("OpenMM platform: %s", platform.getName())
            t0 = time.time()
            try:
                topology, positions = build_model(Path(pdb), None)
                start_pdb, traj = simulate(topology, positions, out_dir, mcfg, seed=2000 + rep,
                                           platform=platform)
                m = analyse(start_pdb, traj, keep, contact_res)
                m["seconds"] = round(time.time() - t0, 1)
                write_json(m, mfile)
                LOG.info("  %s rep%d done in %.0f s (RMSF %.2f A)", system, rep, m["seconds"],
                         m["rmsf_mean"])
                rows.append({"system": system, "replica": rep, **m})
            except Exception as err:                                # noqa: BLE001
                LOG.error("  %s rep%d failed: %s", system, rep, err)
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df.drop(columns=["rmsf_per_residue"], errors="ignore").to_csv(
        cfg.results("deletion_md_runs.csv"), index=False)
    summarise(cfg, df)
    return df


def summarise(cfg, df: pd.DataFrame) -> dict:
    from scipy.stats import mannwhitneyu
    out = {}
    for metric in ("rmsf_mean", "rmsd_mean", "rg_mean", "contact_sasa_mean",
                   "native_contacts_retained"):
        if metric not in df:
            continue
        wt = df.loc[df.system == "WT", metric].dropna()
        de = df.loc[df.system == "DEL", metric].dropna()
        p = float(mannwhitneyu(wt, de).pvalue) if min(len(wt), len(de)) >= 3 else None
        out[metric] = {"WT_mean": round(float(wt.mean()), 3), "WT_sd": round(float(wt.std()), 3),
                       "DEL_mean": round(float(de.mean()), 3), "DEL_sd": round(float(de.std()), 3),
                       "difference": round(float(de.mean() - wt.mean()), 3),
                       "mannwhitney_p": p, "n_replicas": [int(len(wt)), int(len(de))]}
    # per-residue RMSF difference, averaged over replicas
    per = {}
    for system in ("WT", "DEL"):
        rows = df.loc[df.system == system, "rmsf_per_residue"].dropna()
        if len(rows):
            allr = {}
            for d in rows:
                for k, v in d.items():
                    allr.setdefault(int(k), []).append(v)
            per[system] = {k: float(np.mean(v)) for k, v in allr.items()}
    if "WT" in per and "DEL" in per:
        shared = sorted(set(per["WT"]) & set(per["DEL"]))
        out["rmsf_per_residue"] = {"residue": shared,
                                   "WT": [per["WT"][r] for r in shared],
                                   "DEL": [per["DEL"][r] for r in shared]}
    write_json(out, cfg.results("deletion_md_summary.json"))
    for k, v in out.items():
        if k == "rmsf_per_residue":
            continue
        LOG.info("  %-26s WT %.3f  DEL %.3f  (diff %+.3f, p=%s)", k, v["WT_mean"], v["DEL_mean"],
                 v["difference"], f"{v['mannwhitney_p']:.3g}" if v["mannwhitney_p"] else "na")
    return out


# ---------------------------------------------------------------- statistics

def _exact_u_null(m: int, n: int) -> np.ndarray:
    """Exact null distribution of the Mann-Whitney U statistic (no ties)."""
    from itertools import combinations
    us = [sum(c) - m * (m + 1) // 2 for c in combinations(range(1, m + n + 1), m)]
    return np.bincount(us, minlength=m * n + 1) / len(us)


def hodges_lehmann(wt, de, alpha: float = 0.05) -> dict:
    """Hodges-Lehmann shift (deletion minus wild type) with its exact
    distribution-free confidence interval. The achieved coverage is reported
    (96.8% for 5 replicas per group)."""
    wt, de = np.asarray(wt, float), np.asarray(de, float)
    m, n = len(wt), len(de)
    diffs = np.sort((de[None, :] - wt[:, None]).ravel())
    cdf = np.cumsum(_exact_u_null(m, n))
    k = int(np.searchsorted(cdf, alpha / 2, side="right")) - 1     # largest k with P(U<=k) <= a/2
    if k < 0:
        return {"shift": float(np.median(diffs)), "ci_low": None, "ci_high": None, "ci_level": None}
    return {"shift": float(np.median(diffs)), "ci_low": float(diffs[k]),
            "ci_high": float(diffs[m * n - 1 - k]), "ci_level": float(1 - 2 * cdf[k])}


def supplementary_table(cfg, df: pd.DataFrame):
    """Per-replica values for the supplement: rounded, without the run time."""
    keep = ["system", "replica", "rmsd_mean", "rg_mean", "rmsf_mean", "contact_sasa_mean",
            "native_contacts_retained", "n_native_contacts", "n_residues_compared", "n_frames"]
    out = cfg.results("supplementary_md_per_replica.csv")
    df[keep].round(2).to_csv(out, index=False, float_format="%.2f")
    return out


def stats(cfg) -> dict:
    """Per-metric shift with exact interval, Mann-Whitney p, and between-replica
    spread (SD ratio, Brown-Forsythe test), from the saved per-replica table."""
    from scipy.stats import levene, mannwhitneyu
    df = pd.read_csv(require(cfg.results("deletion_md_runs.csv"), "md"))
    summ_f = cfg.results("deletion_md_summary.json")
    summ = read_json(summ_f) if summ_f.exists() else {}
    out = {"n_replicas": {s: int((df.system == s).sum()) for s in ("WT", "DEL")},
           "residues_compared": int(df.n_residues_compared.iloc[0]),
           "production_ns": float(cfg["md"]["production_ns"]), "metrics": {}}
    for metric in ("rmsd_mean", "rg_mean", "rmsf_mean", "contact_sasa_mean", "native_contacts_retained"):
        wt = df.loc[df.system == "WT", metric].dropna().to_numpy()
        de = df.loc[df.system == "DEL", metric].dropna().to_numpy()
        row = {"wt_values": [round(float(x), 4) for x in wt], "del_values": [round(float(x), 4) for x in de],
               "wt_mean": float(wt.mean()), "wt_sd": float(wt.std(ddof=1)),
               "del_mean": float(de.mean()), "del_sd": float(de.std(ddof=1)),
               "mean_difference": float(de.mean() - wt.mean())}
        constant = np.ptp(np.concatenate([wt, de])) == 0
        if not constant:
            row.update(hodges_lehmann(wt, de))
            row["mannwhitney_p"] = float(mannwhitneyu(wt, de).pvalue)
            row["sd_ratio_del_over_wt"] = float(de.std(ddof=1) / wt.std(ddof=1)) if wt.std(ddof=1) else None
            row["brown_forsythe_p"] = float(levene(wt, de, center="median").pvalue)
        else:
            row["note"] = "identical in every replica; no test"
        s = summ.get(metric)
        if s:   # compare with the summary
            row["matches_summary"] = bool(abs(round(row["wt_mean"], 3) - s["WT_mean"]) < 1e-3 and
                                          abs(round(row["del_mean"], 3) - s["DEL_mean"]) < 1e-3)
        out["metrics"][metric] = row
    write_json(out, cfg.results("deletion_md_stats.json"))
    supplementary_table(cfg, df)
    for k, r in out["metrics"].items():
        if "shift" in r:
            LOG.info("  %-26s shift %+.3f (%.1f%% CI %+.3f to %+.3f); MWU p=%.3f; SD ratio %.2f, "
                     "Brown-Forsythe p=%.3f", k, r["shift"], 100 * (r["ci_level"] or 0), r["ci_low"],
                     r["ci_high"], r["mannwhitney_p"], r["sd_ratio_del_over_wt"] or float("nan"),
                     r["brown_forsythe_p"])
    bad = [k for k, r in out["metrics"].items() if r.get("matches_summary") is False]
    if bad:
        LOG.warning("Per-replica table does not reproduce the summary for: %s", ", ".join(bad))
    return out
