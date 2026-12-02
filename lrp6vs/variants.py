"""Step 2: build one table of LRP6 missense variants (ClinVar + gnomAD + literature).

One row per amino-acid change (e.g. R611C), with ClinVar class, review stars and
condition, gnomAD allele frequency, and any entry from inputs/literature_variants.csv.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

from .protein import load_protein
from .utils import LOG, parse_protein_change, read_json, require, variant_name

CLASS_MAP = {
    "pathogenic": "P/LP", "likely pathogenic": "P/LP", "pathogenic/likely pathogenic": "P/LP",
    "benign": "B/LB", "likely benign": "B/LB", "benign/likely benign": "B/LB",
    "uncertain significance": "VUS",
    "conflicting classifications of pathogenicity": "conflicting",
    "conflicting interpretations of pathogenicity": "conflicting",
}
STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, conflicting interpretations": 1,
    "criteria provided, single submitter": 1,
}
GENERIC_TRAITS = {"not provided", "not specified", "inborn genetic diseases", "see cases"}


def disease_groups(traits: list[str], keywords: dict) -> set:
    found = set()
    for t in traits:
        tl = t.lower()
        if tl in GENERIC_TRAITS:
            continue
        hit = False
        for group, words in keywords.items():
            if any(w in tl for w in words):
                found.add(group)
                hit = True
        if not hit and "lrp6-related" not in tl:
            found.add("OTHER")
    return found


def _clinvar_protein_change(rec: dict, refseq: str):
    title = rec.get("title", "")
    if refseq in title:
        p = parse_protein_change(title)
        if p:
            return p
    for part in (rec.get("protein_change") or "").split(","):
        p = parse_protein_change(part.strip())
        if p:
            return p
    return None


def parse_clinvar(cfg, info) -> pd.DataFrame:
    gene = cfg["project"]["gene"]
    refseq = cfg["project"]["refseq_transcript"]
    keywords = cfg["variants"]["disease_keywords"]
    rows, bad = [], 0
    for rec in read_json(require(cfg.raw("clinvar_esummary.json"), "download")):
        genes = [g.get("symbol") for g in rec.get("genes", [])]
        if genes != [gene] or "missense variant" not in rec.get("molecular_consequence_list", []):
            continue
        p = _clinvar_protein_change(rec, refseq)
        if p is None:
            continue
        ref, pos, alt = p
        if not info.ref_matches(ref, pos):
            bad += 1
            continue
        g = rec.get("germline_classification", {}) or {}
        traits = [t.get("trait_name", "") for t in g.get("trait_set", [])]
        rows.append({
            "variant": variant_name(ref, pos, alt), "pos": pos, "ref": ref, "alt": alt,
            "accession": rec.get("accession"), "class_raw": g.get("description", ""),
            "class_group": CLASS_MAP.get(g.get("description", "").lower(), "other"),
            "stars": STARS.get(g.get("review_status", ""), 0),
            "last_evaluated": g.get("last_evaluated", ""),
            "traits": "; ".join(traits),
            "disease": ",".join(sorted(disease_groups(traits, keywords))),
        })
    if bad:
        LOG.warning("ClinVar: %d missense records skipped (reference amino acid does not match UniProt)", bad)
    return pd.DataFrame(rows)


def _consensus(groups: set) -> str:
    if "P/LP" in groups and "B/LB" in groups:
        return "conflicting"
    for g in ("P/LP", "B/LB", "conflicting", "VUS"):
        if g in groups:
            return g
    return "other"


def aggregate_clinvar(rec: pd.DataFrame, min_stars: int) -> pd.DataFrame:
    if rec.empty:
        return pd.DataFrame(columns=["variant"])
    out = []
    for var, g in rec.groupby("variant"):
        strong = g[g.stars >= min_stars]
        dis = g[g.class_group.isin(["P/LP", "VUS", "conflicting"])].disease
        out.append({
            "variant": var,
            "clinvar_class": _consensus(set(g.class_group)),
            "clinvar_label_class": _consensus(set(strong.class_group)) if len(strong) else "none",
            "clinvar_any_plp": bool((g.class_group == "P/LP").any()),
            "clinvar_stars": int(g.stars.max()),
            "clinvar_n_records": len(g),
            "clinvar_accessions": ";".join(sorted(g.accession.dropna())),
            "clinvar_traits": "; ".join(sorted({t for s in g.traits for t in s.split("; ") if t})),
            "clinvar_disease": ",".join(sorted({d for s in dis for d in s.split(",") if d})),
        })
    return pd.DataFrame(out)


def parse_gnomad(cfg, info) -> pd.DataFrame:
    gene = read_json(require(cfg.raw("gnomad_variants.json"), "download"))
    tx = cfg["project"]["ensembl_transcript"]
    rows = []
    for v in gene["variants"]:
        if v.get("consequence") != "missense_variant" or v.get("transcript_id") != tx:
            continue
        p = parse_protein_change(v.get("hgvsp"))
        if p is None or not info.ref_matches(p[0], p[1]):
            continue
        ac = an = 0
        passed = False
        for key in ("exome", "genome"):
            d = v.get(key)
            if d:
                ac += d.get("ac") or 0
                an += d.get("an") or 0
                passed |= not d.get("filters")
        if an == 0:
            continue
        rows.append({"variant": variant_name(*p), "ac": ac, "an": an, "af": ac / an, "pass": passed})
    df = pd.DataFrame(rows)
    if df.empty:
        return pd.DataFrame(columns=["variant", "gnomad_ac", "gnomad_af", "gnomad_pass", "gnomad_n_snvs"])
    return (df.groupby("variant")
            .agg(gnomad_ac=("ac", "sum"), gnomad_af=("af", "sum"), gnomad_pass=("pass", "any"),
                 gnomad_n_snvs=("af", "size"))
            .reset_index())


LIT_COLUMNS = ["variant", "disease_group", "phenotype", "functional_assay", "functional_result",
               "source", "doi", "notes"]


def load_literature(cfg, info) -> pd.DataFrame:
    path = cfg.inputs("literature_variants.csv")
    empty = pd.DataFrame(columns=["variant", "lit_disease", "lit_phenotype", "lit_assay",
                                  "lit_functional", "lit_source", "lit_doi"])
    if not path.exists():
        LOG.warning("No literature table at %s", path)
        return empty
    lit = pd.read_csv(path, comment="#", dtype=str).fillna("")
    missing = set(LIT_COLUMNS) - set(lit.columns)
    if missing:
        raise ValueError(f"{path.name} is missing columns: {sorted(missing)}")
    keep = []
    for _, r in lit.iterrows():
        p = parse_protein_change(r.variant)
        if p is None:
            LOG.warning("Literature: cannot read variant %r, skipped", r.variant)
            continue
        if not info.ref_matches(p[0], p[1]):
            LOG.warning("Literature: %s reference amino acid does not match UniProt, skipped", r.variant)
            continue
        keep.append({**r.to_dict(), "variant": variant_name(*p)})
    if not keep:
        return empty
    lit = pd.DataFrame(keep)

    def join(s):
        return "; ".join(sorted({x for x in s if x}))

    return (lit.groupby("variant")
            .agg(lit_disease=("disease_group", join), lit_phenotype=("phenotype", join),
                 lit_assay=("functional_assay", join), lit_functional=("functional_result", join),
                 lit_source=("source", join), lit_doi=("doi", join))
            .reset_index())


def build_variant_table(cfg) -> pd.DataFrame:
    info = load_protein(cfg)
    vcfg = cfg["variants"]
    cv_records = parse_clinvar(cfg, info)
    cv_records.to_csv(cfg.processed("clinvar_missense_records.csv"), index=False)
    cv = aggregate_clinvar(cv_records, vcfg["clinvar_min_stars"])
    gn = parse_gnomad(cfg, info)
    lit = load_literature(cfg, info)

    names = sorted(set(cv.variant) | set(gn.variant) | set(lit.variant),
                   key=lambda v: (parse_protein_change(v)[1], v))
    df = pd.DataFrame({"variant": names})
    df[["ref", "pos", "alt"]] = pd.DataFrame([parse_protein_change(v) for v in df.variant], index=df.index)
    df["domain"] = df.pos.map(info.domain_of)
    df = df.merge(cv, on="variant", how="left").merge(gn, on="variant", how="left").merge(lit, on="variant", how="left")
    df["in_clinvar"] = df.clinvar_class.notna()
    df["in_gnomad"] = df.gnomad_af.notna()
    df["in_literature"] = df.lit_source.notna()
    for c in ("clinvar_class", "clinvar_label_class"):
        df[c] = df[c].fillna("none")
    df["clinvar_any_plp"] = df.clinvar_any_plp.astype("boolean").fillna(False).astype(bool)
    df["gnomad_af"] = df.gnomad_af.fillna(0.0)
    df["gnomad_ac"] = df.gnomad_ac.fillna(0).astype(int)

    def dis(row):
        groups = set()
        for col in ("clinvar_disease", "lit_disease"):
            v = row.get(col)
            if isinstance(v, str) and v:
                groups |= {g.strip().upper() for g in re.split(r"[;,]", v) if g.strip()}
        return ",".join(sorted(groups))

    df["disease_group"] = df.apply(dis, axis=1)

    label = pd.Series(np.nan, index=df.index)
    source = pd.Series("", index=df.index)
    plp, blb = df.clinvar_label_class == "P/LP", df.clinvar_label_class == "B/LB"
    label[plp], source[plp] = 1.0, "ClinVar P/LP"
    label[blb], source[blb] = 0.0, "ClinVar B/LB"
    if vcfg.get("use_gnomad_controls", True):
        ctrl = (label.isna() & (df.gnomad_af >= vcfg["control_min_af"]) & ~df.clinvar_any_plp
                & (df.disease_group == ""))
        label[ctrl], source[ctrl] = 0.0, f"gnomAD AF>={vcfg['control_min_af']:g}"
    df["label_clinical"] = label
    df["label_clinical_source"] = source

    df.to_csv(cfg.processed("variants.csv"), index=False)
    LOG.info("Variant table: %d missense variants (ClinVar %d, gnomAD %d, literature %d)",
             len(df), int(df.in_clinvar.sum()), int(df.in_gnomad.sum()), int(df.in_literature.sum()))
    LOG.info("Clinical labels: %d pathogenic, %d benign or controls",
             int((label == 1).sum()), int((label == 0).sum()))
    return df
