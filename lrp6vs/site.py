"""gnomAD evidence at the variant site, used by PM2 and by the PVS1 exon check.

Records from gnomAD v4: whether the variant or any variant at the same position is
present, read depth at the position in exomes and genomes, allele numbers of the
variants called nearby, and predicted loss-of-function variants in the skipped exon
(used by the PVS1 decision tree). The genomic position is derived from the Ensembl
exon map and the HGVS notation in config.yaml.
"""

from __future__ import annotations

import re

import pandas as pd

from .utils import LOG, http_post, read_json, require, write_json

GNOMAD_API = "https://gnomad.broadinstitute.org/api"
LOF = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant"}
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}

COVERAGE_QUERY = """
query Cov($chrom: String!, $start: Int!, $stop: Int!, $dataset: DatasetId!) {
  region(chrom: $chrom, start: $start, stop: $stop, reference_genome: GRCh38) {
    coverage(dataset: $dataset) {
      exome { pos mean median over_20 }
      genome { pos mean median over_20 }
    }
  }
}"""


def genomic_position(cfg) -> dict:
    """Genomic coordinate of an intronic c. variant next to an exon (e.g. c.845-1G>A)."""
    hg = cfg["splice_variant"]["hgvs_c"]
    m = re.search(r"c\.(\d+)([+-]\d+)([ACGT])>([ACGT])", hg)
    if not m:
        raise ValueError(f"cannot parse {hg}")
    c_pos, offset, ref, alt = int(m.group(1)), int(m.group(2)), m.group(3), m.group(4)
    ex = pd.read_csv(require(cfg.processed("exon_map.csv"), "deletion"))
    minus = ex.sort_values("exon").g_start.is_monotonic_decreasing
    if offset < 0:                                    # acceptor side: c_pos is an exon's first base
        row = ex[ex.c_start == c_pos].iloc[0]
        anchor = row.g_end if minus else row.g_start
    else:                                             # donor side: c_pos is an exon's last base
        row = ex[ex.c_end == c_pos].iloc[0]
        anchor = row.g_start if minus else row.g_end
    pos = int(anchor - offset) if minus else int(anchor + offset)
    g_ref, g_alt = (COMP[ref], COMP[alt]) if minus else (ref, alt)
    return {"pos": pos, "ref": g_ref, "alt": g_alt, "strand": "-" if minus else "+",
            "exon": int(row.exon), "exon_g_start": int(row.g_start), "exon_g_end": int(row.g_end)}


def _coverage(cfg, chrom: str, pos: int) -> dict:
    cache = cfg.raw("gnomad_site_coverage.json")
    if cache.exists():
        data = read_json(cache)
    else:
        body = {"query": COVERAGE_QUERY,
                "variables": {"chrom": chrom, "start": pos - 50, "stop": pos + 50,
                              "dataset": cfg["download"]["gnomad_dataset"]}}
        data = http_post(GNOMAD_API, json_body=body).json()
        write_json(data, cache)
    cov = data["data"]["region"]["coverage"]
    out = {}
    for kind in ("exome", "genome"):
        bins = cov.get(kind) or []
        if not bins:
            out[kind] = None
            continue
        best = min(bins, key=lambda b: abs(b["pos"] - pos))
        out[kind] = {"bin_pos": best["pos"], "mean_depth": round(best["mean"], 1),
                     "median_depth": best["median"], "fraction_over_20x": best["over_20"]}
    return out


def run(cfg, window_bp: int = 8) -> dict:
    site = genomic_position(cfg)
    g = read_json(require(cfg.raw("gnomad_variants.json"), "download"))["variants"]
    chrom = g[0]["variant_id"].split("-")[0]
    vid = f"{chrom}-{site['pos']}-{site['ref']}-{site['alt']}"
    at_pos = [x["variant_id"] for x in g if x["pos"] == site["pos"]]

    near = []
    for x in g:
        if 0 < abs(x["pos"] - site["pos"]) <= window_bp:
            near.append({"variant_id": x["variant_id"], "distance_bp": abs(x["pos"] - site["pos"]),
                         "consequence": x["consequence"],
                         "exome_an": (x.get("exome") or {}).get("an"),
                         "genome_an": (x.get("genome") or {}).get("an")})
    ex_an = [n["exome_an"] for n in near if n["exome_an"]]
    ge_an = [n["genome_an"] for n in near if n["genome_an"]]

    lo, hi = site["exon_g_start"] - 2, site["exon_g_end"] + 2
    lof = []
    for x in g:
        if lo <= x["pos"] <= hi and x["consequence"] in LOF:
            ac = sum((x.get(k) or {}).get("ac", 0) for k in ("exome", "genome"))
            an = sum((x.get(k) or {}).get("an", 0) for k in ("exome", "genome"))
            lof.append({"variant_id": x["variant_id"], "consequence": x["consequence"],
                        "ac": ac, "an": an, "af": ac / an if an else 0.0,
                        "flags": x.get("flags", [])})
    lof = [v for v in lof if v["variant_id"] != vid]
    common_af = float(cfg["splice_variant"].get("exon_lof_common_af", 1e-3))

    out = {
        "variant": cfg["splice_variant"]["hgvs_c"],
        "gnomad_id": vid, "strand": site["strand"],
        "gnomad_dataset": cfg["download"]["gnomad_dataset"],
        "present_in_gnomad": vid in at_pos,
        "any_variant_at_position": at_pos,
        "coverage": _coverage(cfg, chrom, site["pos"]),
        "window_bp": window_bp,
        "variants_within_window": len(near),
        "nearest_variants": sorted(near, key=lambda n: n["distance_bp"]),
        "exome_an_min_within_window": min(ex_an) if ex_an else None,
        "exome_an_max_within_window": max(ex_an) if ex_an else None,
        "genome_an_within_window": ge_an,
        "skipped_exon": site["exon"],
        "skipped_exon_g_start": min(site["exon_g_start"], site["exon_g_end"]),
        "skipped_exon_g_end": max(site["exon_g_start"], site["exon_g_end"]),
        "exon_lof_variants": lof,
        "exon_lof_count": len(lof),
        # gnomAD lists a variant even when every carrier genotype failed its filters, so the
        # allele count can be zero; such a variant was not observed and is counted apart
        "exon_lof_observed_count": sum(1 for v in lof if v["ac"] > 0),
        "exon_lof_max_af": max((v["af"] for v in lof), default=0.0),
        "exon_lof_common_threshold": common_af,
        "exon_lof_common": any(v["af"] >= common_af for v in lof),
    }
    write_json(out, cfg.results("variant_site_gnomad.json"))
    cov = out["coverage"]
    LOG.info("gnomAD site %s: present=%s; exome depth %s, genome depth %s; %d variants within %d bp "
             "(exome AN %s to %s); %d pLoF in exon %d, max AF %.1e",
             vid, out["present_in_gnomad"],
             cov["exome"]["mean_depth"] if cov.get("exome") else "na",
             cov["genome"]["mean_depth"] if cov.get("genome") else "na",
             len(near), window_bp, out["exome_an_min_within_window"],
             out["exome_an_max_within_window"], len(lof), site["exon"], out["exon_lof_max_af"])
    return out
