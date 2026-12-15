"""ClinVar records in the skipped exon and at its splice sites.

The PVS1 decision tree calls a region critical when non-truncating pathogenic
variants lie in it (Abou Tayoun et al. 2018, Figure 1, footnote c). The variant
table built in step 2 holds missense variants only, so it cannot answer that
question for in-frame insertions and deletions. This step asks ClinVar for every
record whose position falls in the skipped exon, or within `flank_bp` of it,
whatever its type, and keeps for each record its classification, its molecular
consequence, who submitted it and the papers the submitters cite.

It also reads back the record of the variant itself, so that the paper can say
who submitted it and how it is classified on the day of the query.

Outputs: clinvar_region_records.csv and clinvar_region_summary.json.
"""

from __future__ import annotations

import datetime as _dt
import re
import time
import xml.etree.ElementTree as ET

import pandas as pd

from .utils import LOG, http_get, read_json, write_json

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TRUNCATING = {"nonsense", "frameshift variant", "splice donor variant", "splice acceptor variant",
              "stop gained"}
NON_TRUNCATING = {"missense variant", "inframe_deletion", "inframe_insertion", "inframe_indel",
                  "inframe deletion", "inframe insertion", "inframe indel", "protein altering variant"}
PLP = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}


def exon_interval(cfg) -> dict:
    """GRCh38 interval of the skipped exon.

    Taken from the gnomAD site output when it carries the exon bounds, otherwise
    derived from the variant position: for a canonical acceptor variant (c.N-1)
    the first base of the exon is one base 3' of the variant, and the exon is as
    long as the coding nucleotides removed.
    """
    site = read_json(cfg.results("variant_site_gnomad.json"))
    cons = read_json(cfg.results("deletion_consequence.json"))
    chrom, pos = site["gnomad_id"].split("-")[:2]
    pos = int(pos)
    if "skipped_exon_g_start" in site:
        lo, hi = sorted((int(site["skipped_exon_g_start"]), int(site["skipped_exon_g_end"])))
        return {"chrom": chrom, "start": lo, "end": hi, "variant_pos": pos, "source": "exon map"}
    m = re.search(r"c\.(\d+)([+-])(\d+)", cfg["splice_variant"]["hgvs_c"])
    if not m:
        raise ValueError("cannot read the intronic offset from splice_variant.hgvs_c")
    offset = int(m.group(3)) * (1 if m.group(2) == "+" else -1)
    length = int(cons["coding_nt_removed"])
    minus = site["strand"] == "-"
    # step from the variant to the nearest exonic base, in genome coordinates
    toward_exon = (1 if offset < 0 else -1) * (-1 if minus else 1)
    edge = pos + toward_exon * abs(offset)
    other = edge + toward_exon * (length - 1)
    lo, hi = sorted((edge, other))
    return {"chrom": chrom, "start": lo, "end": hi, "variant_pos": pos,
            "source": "derived from the variant position and the length of the skipped exon"}


def _ncbi(cfg, **extra) -> dict:
    p = {"tool": "lrp6_variant_pipeline", **extra}
    if cfg["download"].get("ncbi_email"):
        p["email"] = cfg["download"]["ncbi_email"]
    if cfg["download"].get("ncbi_api_key"):
        p["api_key"] = cfg["download"]["ncbi_api_key"]
    return p


def _fetch(cfg, iv: dict, flank_bp: int, force: bool) -> dict:
    cache = cfg.raw("clinvar_region.json")
    if cache.exists() and not force:
        LOG.info("Already downloaded: %s", cache.name)
        return read_json(cache)
    delay = 0.12 if cfg["download"].get("ncbi_api_key") else 0.4
    term = f"{iv['chrom']}[chr] AND {iv['start'] - flank_bp}:{iv['end'] + flank_bp}[chrpos38]"
    ids = http_get(f"{EUTILS}/esearch.fcgi", params=_ncbi(
        cfg, db="clinvar", term=term, retmax=10000, retmode="json")).json()["esearchresult"]["idlist"]
    time.sleep(delay)
    summ, xml = {}, ""
    if ids:
        res = http_get(f"{EUTILS}/esummary.fcgi", params=_ncbi(
            cfg, db="clinvar", id=",".join(ids), retmode="json")).json()["result"]
        summ = {u: res[u] for u in res["uids"]}
        time.sleep(delay)
        xml = http_get(f"{EUTILS}/efetch.fcgi", params=_ncbi(
            cfg, db="clinvar", rettype="vcv", is_variationid="", id=",".join(ids))).text
    data = {"term": term, "queried": _dt.date.today().isoformat(), "ids": ids,
            "esummary": summ, "vcv_xml": xml}
    write_json(data, cache)
    return data


def run(cfg, flank_bp: int = 25, force: bool = False) -> dict:
    iv = exon_interval(cfg)
    data = _fetch(cfg, iv, flank_bp, force)
    gene = cfg["project"]["gene"]

    sub = {}
    if data["vcv_xml"]:
        for va in ET.fromstring(data["vcv_xml"]).iter("VariationArchive"):
            rows = []
            for ca in va.iter("ClinicalAssertion"):
                acc, cl = ca.find("ClinVarAccession"), ca.find("Classification")
                rows.append({
                    "scv": acc.get("Accession") if acc is not None else "",
                    "submitter": acc.get("SubmitterName") if acc is not None else "",
                    "classification": cl.findtext("GermlineClassification") if cl is not None else "",
                    "pmids": sorted({i.text for i in ca.iterfind(".//Citation/ID[@Source='PubMed']")}),
                })
            sub[va.get("Accession")] = rows

    recs = []
    for uid in data["ids"]:
        r = data["esummary"][uid]
        g = r.get("germline_classification", {}) or {}
        start = stop = None
        for vs in r.get("variation_set", []):
            for loc in vs.get("variation_loc", []):
                if loc.get("assembly_name") == "GRCh38":
                    start, stop = int(loc["start"]), int(loc["stop"])
        cons = [c.lower() for c in r.get("molecular_consequence_list", [])]
        cls = (g.get("description") or "").lower()
        in_exon = start is not None and stop >= iv["start"] and start <= iv["end"]
        subs = sub.get(r.get("accession"), [])
        recs.append({
            "accession": r.get("accession"), "name": r.get("title"),
            "genes": ",".join(x.get("symbol", "") for x in r.get("genes", [])),
            "grch38_start": start, "grch38_stop": stop,
            "classification": g.get("description", ""), "review_status": g.get("review_status", ""),
            "consequences": "; ".join(cons), "protein_change": r.get("protein_change", ""),
            "in_skipped_exon": bool(in_exon),
            "distance_from_exon_bp": 0 if in_exon else (
                None if start is None else min(abs(start - iv["start"]), abs(start - iv["end"]),
                                               abs(stop - iv["start"]), abs(stop - iv["end"]))),
            "is_plp": cls in PLP,
            "is_truncating": bool(TRUNCATING & set(cons)),
            "is_non_truncating_coding": bool(NON_TRUNCATING & set(cons)) and not (TRUNCATING & set(cons)),
            "n_submitters": len({s["submitter"] for s in subs}),
            "submitters": "; ".join(sorted({s["submitter"] for s in subs})),
            "submitted_classifications": "; ".join(sorted({s["classification"] for s in subs if s["classification"]})),
            "pmids_cited_by_submitters": ";".join(sorted({p for s in subs for p in s["pmids"]})),
        })
    df = pd.DataFrame(recs)
    if len(df):
        df = df.sort_values("grch38_start", ascending=False).reset_index(drop=True)
    df.to_csv(cfg.results("clinvar_region_records.csv"), index=False)

    own_name = cfg["splice_variant"]["hgvs_c"].split(":")[-1]
    own = df[df.name.str.contains(re.escape(own_name), na=False)] if len(df) else df
    inex = df[df.in_skipped_exon] if len(df) else df
    plp_nt = inex[inex.is_plp & inex.is_non_truncating_coding] if len(inex) else inex
    plp_tr = inex[inex.is_plp & inex.is_truncating] if len(inex) else inex
    splice = df[(~df.in_skipped_exon) & (df.distance_from_exon_bp <= 2)] if len(df) else df
    other_plp_splice = splice[splice.is_plp & ~splice.accession.isin(own.accession)] if len(splice) else splice
    pmids = sorted({p for s in df.pmids_cited_by_submitters for p in str(s).split(";") if p}) if len(df) else []
    out = {
        "gene": gene, "query": data["term"], "queried": data["queried"],
        "skipped_exon_interval_grch38": [iv["chrom"], iv["start"], iv["end"]],
        "interval_source": iv["source"], "flank_bp": flank_bp,
        "n_records": int(len(df)),
        "n_records_in_exon": int(len(inex)),
        "in_exon_by_classification": inex.classification.value_counts().to_dict() if len(inex) else {},
        "in_exon_by_consequence": inex.consequences.value_counts().to_dict() if len(inex) else {},
        "n_missense_in_exon": int(inex.consequences.str.contains("missense").sum()) if len(inex) else 0,
        "n_inframe_indel_in_exon": int(inex.consequences.str.contains("inframe").sum()) if len(inex) else 0,
        "n_plp_non_truncating_in_exon": int(len(plp_nt)),
        "plp_non_truncating_in_exon": plp_nt.accession.tolist() if len(plp_nt) else [],
        "n_plp_truncating_in_exon": int(len(plp_tr)),
        "plp_truncating_in_exon": plp_tr.name.tolist() if len(plp_tr) else [],
        "n_other_plp_at_canonical_splice_sites": int(len(other_plp_splice)),
        "variant_record": ({
            "accession": own.accession.iloc[0], "classification": own.classification.iloc[0],
            "review_status": own.review_status.iloc[0], "n_submitters": int(own.n_submitters.iloc[0]),
            "submitters": own.submitters.iloc[0],
        } if len(own) else None),
        "pmids_cited_by_submitters": pmids,
    }
    write_json(out, cfg.results("clinvar_region_summary.json"))
    LOG.info("ClinVar region %s (queried %s): %d records, %d in the exon; P/LP non-truncating in the "
             "exon: %d; P/LP truncating in the exon: %d; other P/LP at its splice sites: %d",
             data["term"], data["queried"], len(df), len(inex), len(plp_nt), len(plp_tr),
             len(other_plp_splice))
    if out["variant_record"]:
        vr = out["variant_record"]
        LOG.info("The variant's own record %s: %s, %d submitter(s): %s",
                 vr["accession"], vr["classification"], vr["n_submitters"], vr["submitters"])
    return out
