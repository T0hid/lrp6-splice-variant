"""Step 1: download every public data source into data/raw.

Sources
- UniProt: sequence and annotation (domains, disulfides, glycosylation)
- AlphaFold DB: predicted structure, per-residue confidence, AlphaMissense scores
- RCSB PDB: every experimental structure that contains LRP6 (complexes with DKK1, SOST, Wnt ...)
- ClinVar (NCBI E-utilities): clinical classifications
- gnomAD (GraphQL API): population allele frequencies
- dbNSFP through MyVariant.info: REVEL, AlphaMissense, PolyPhen2, PROVEAN, SIFT, ESM1b, phyloP
A manifest with dates and versions is written so the run can be reported and repeated.
"""

from __future__ import annotations

import datetime as dt
import time

from .utils import LOG, download_file, http_get, http_post, read_json, write_json

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GNOMAD_API = "https://gnomad.broadinstitute.org/api"
MYVARIANT = "https://myvariant.info/v1"
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"

DBNSFP_FIELDS = ",".join([
    "dbnsfp.aa", "dbnsfp.ensembl.transcriptid", "dbnsfp.revel.score", "dbnsfp.alphamissense.score",
    "dbnsfp.esm1b.score", "dbnsfp.polyphen2.hdiv.score", "dbnsfp.provean.score", "dbnsfp.sift.score",
    "dbnsfp.phylop.100way_vertebrate.score",
])


def download_all(cfg, force: bool = False) -> dict:
    manifest = {"downloaded": dt.datetime.now().isoformat(timespec="seconds"), "sources": {}}
    m = manifest["sources"]
    m["uniprot"] = download_uniprot(cfg, force)
    m["alphafold"] = download_alphafold(cfg, force)
    if cfg["download"].get("pdb", True):
        m["pdb"] = download_pdb(cfg, force)
    m["clinvar"] = download_clinvar(cfg, force)
    m["gnomad"] = download_gnomad(cfg, force)
    m["dbnsfp"] = download_dbnsfp(cfg, force)
    write_json(manifest, cfg.raw("download_manifest.json"))
    LOG.info("All downloads finished. Manifest: %s", cfg.raw("download_manifest.json"))
    return manifest


def download_uniprot(cfg, force=False) -> dict:
    acc = cfg["project"]["uniprot"]
    out = cfg.raw("uniprot.json")
    download_file(f"https://rest.uniprot.org/uniprotkb/{acc}.json", out, force)
    entry = read_json(out)
    return {"accession": acc, "entry_version": entry.get("entryAudit", {}).get("entryVersion"),
            "sequence_version": entry.get("entryAudit", {}).get("sequenceVersion"),
            "length": entry["sequence"]["length"], "file": out.name}


def download_alphafold(cfg, force=False) -> dict:
    acc = cfg["project"]["uniprot"]
    api = cfg.raw("alphafold_api.json")
    if force or not api.exists():
        write_json(http_get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}").json(), api)
    info = read_json(api)[0]
    download_file(info["pdbUrl"], cfg.raw("alphafold_model.pdb"), force)
    download_file(info["amAnnotationsUrl"], cfg.raw("alphamissense.csv"), force)
    return {"model": info.get("modelEntityId"), "version": info.get("latestVersion"),
            "tool": info.get("toolUsed"), "pdb_url": info["pdbUrl"], "am_url": info["amAnnotationsUrl"]}


def download_pdb(cfg, force=False) -> dict:
    acc = cfg["project"]["uniprot"]
    query = {
        "query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": acc}},
        "return_type": "entry", "request_options": {"return_all_hits": True},
    }
    ids = sorted(x["identifier"] for x in http_post(RCSB_SEARCH, query).json()["result_set"])
    folder = cfg.raw("pdb")
    folder.mkdir(exist_ok=True)
    for pdb_id in ids:
        download_file(f"https://files.rcsb.org/download/{pdb_id}.cif", folder / f"{pdb_id}.cif", force)
    write_json(ids, cfg.raw("pdb_entries.json"))
    LOG.info("PDB entries with %s: %d", acc, len(ids))
    return {"n_entries": len(ids), "entries": ids}


def _ncbi_params(cfg, **extra):
    p = {"tool": "lrp6_variant_pipeline", **extra}
    if cfg["download"].get("ncbi_email"):
        p["email"] = cfg["download"]["ncbi_email"]
    if cfg["download"].get("ncbi_api_key"):
        p["api_key"] = cfg["download"]["ncbi_api_key"]
    return p


def download_clinvar(cfg, force=False) -> dict:
    out = cfg.raw("clinvar_esummary.json")
    gene = cfg["project"]["gene"]
    if out.exists() and not force:
        LOG.info("Already downloaded: %s", out.name)
        recs = read_json(out)
        return {"n_records": len(recs), "file": out.name}
    delay = 0.12 if cfg["download"].get("ncbi_api_key") else 0.4
    search = http_get(f"{EUTILS}/esearch.fcgi", params=_ncbi_params(
        cfg, db="clinvar", term=f"{gene}[gene]", retmax=100000, retmode="json")).json()
    ids = search["esearchresult"]["idlist"]
    LOG.info("ClinVar records for %s: %d", gene, len(ids))
    records = []
    for i in range(0, len(ids), 200):
        batch = ids[i:i + 200]
        res = http_post(f"{EUTILS}/esummary.fcgi", data=_ncbi_params(
            cfg, db="clinvar", id=",".join(batch), retmode="json")).json()["result"]
        records.extend(res[u] for u in res["uids"])
        time.sleep(delay)
    write_json(records, out)
    return {"n_records": len(records), "file": out.name}


GNOMAD_QUERY = """
query GeneVariants($gene: String!, $dataset: DatasetId!) {
  gene(gene_symbol: $gene, reference_genome: GRCh38) {
    gene_id
    canonical_transcript_id
    variants(dataset: $dataset) {
      variant_id pos ref alt consequence hgvsc hgvsp transcript_id flags
      exome { ac an af filters }
      genome { ac an af filters }
    }
  }
}"""


def download_gnomad(cfg, force=False) -> dict:
    out = cfg.raw("gnomad_variants.json")
    dataset = cfg["download"]["gnomad_dataset"]
    if force or not out.exists():
        body = {"query": GNOMAD_QUERY, "variables": {"gene": cfg["project"]["gene"], "dataset": dataset}}
        data = http_post(GNOMAD_API, body).json()
        if "errors" in data:
            raise RuntimeError(f"gnomAD API error: {data['errors']}")
        write_json(data["data"]["gene"], out)
    else:
        LOG.info("Already downloaded: %s", out.name)
    gene = read_json(out)
    return {"dataset": dataset, "n_variants": len(gene["variants"]),
            "canonical_transcript": gene["canonical_transcript_id"], "file": out.name}


def download_dbnsfp(cfg, force=False) -> dict:
    out = cfg.raw("dbnsfp_myvariant.json")
    meta = http_get(f"{MYVARIANT}/metadata").json()
    version = meta.get("src", {}).get("dbnsfp", {}).get("version")
    if out.exists() and not force:
        LOG.info("Already downloaded: %s", out.name)
        return {"dbnsfp_version": version, "n_records": len(read_json(out)), "file": out.name}
    params = {"q": f"dbnsfp.genename:{cfg['project']['gene']}", "fields": DBNSFP_FIELDS,
              "fetch_all": "true", "assembly": "hg38"}
    hits = []
    page = http_get(f"{MYVARIANT}/query", params=params).json()
    while page.get("hits"):
        hits.extend(page["hits"])
        page = http_get(f"{MYVARIANT}/query", params={"scroll_id": page["_scroll_id"]}).json()
        if page.get("success") is False:
            break
    LOG.info("dbNSFP records: %d (expected %s)", len(hits), page.get("total", "?"))
    write_json(hits, out)
    return {"dbnsfp_version": version, "n_records": len(hits), "file": out.name}
