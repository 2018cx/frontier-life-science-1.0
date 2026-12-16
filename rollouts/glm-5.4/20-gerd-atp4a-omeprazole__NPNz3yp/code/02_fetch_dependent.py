#!/usr/bin/env python3
"""Second-stage acquisition: downloads that depend on lookups made in stage 1.

  * PDB entries that contain the gastric H+/K+-ATPase alpha (P20648) or beta (P51164) subunit
  * PubChem 3-D SDF + computed properties for the named compounds
  * AlphaFold DB model of human ATP4A
  * GEO DataSets search hits (recorded verbatim as JSON, no curation)
  * gnomAD v4 gene constraint / pLoF counts and ClinVar records (raw record counts)
"""
import json, os, sys, time
import requests

RAW = "/app/data/raw"
os.makedirs(RAW, exist_ok=True)
LOG = open(os.path.join(RAW, "fetch2.log"), "a")


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n"); LOG.flush()


def get(url, out=None, tries=3, **kw):
    for i in range(tries):
        try:
            r = requests.get(url, timeout=600, **kw)
            if r.status_code == 200:
                if out:
                    open(out, "wb").write(r.content)
                return r
            log("HTTP", r.status_code, url)
            if r.status_code == 404:
                return None
        except Exception as e:
            log("ERR", type(e).__name__, url)
        time.sleep(5)
    return None


def load(name):
    p = os.path.join(RAW, name)
    return json.load(open(p)) if os.path.exists(p) else None


# ---------------- PDB entries ----------------
entries = set()
for fn in ("rcsb_search_atp4a.json", "rcsb_search_atp4b.json"):
    d = load(fn)
    if d:
        entries |= {h["identifier"] for h in d.get("result_set", [])}
log("PDB entries containing ATP4A/ATP4B:", sorted(entries))
json.dump(sorted(entries), open(os.path.join(RAW, "pdb_entries.json"), "w"))
for e in sorted(entries):
    p = os.path.join(RAW, f"pdb_{e}.cif")
    if not os.path.exists(p):
        get(f"https://files.rcsb.org/download/{e}.cif", p)
    p2 = os.path.join(RAW, f"pdb_{e}_entry.json")
    if not os.path.exists(p2):
        get(f"https://data.rcsb.org/rest/v1/core/entry/{e}", p2)

# ---------------- PubChem ----------------
for n in ["omeprazole", "esomeprazole", "lansoprazole", "pantoprazole", "rabeprazole",
          "vonoprazan", "SCH28080", "famotidine"]:
    d = load(f"pubchem_name_{n}.json")
    if not d:
        continue
    cids = d["IdentifierList"]["CID"]
    cid = cids[0]
    log(n, "CID", cid)
    out = os.path.join(RAW, f"pubchem_{n}_{cid}.sdf")
    if not os.path.exists(out):
        get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d", out)
    out = os.path.join(RAW, f"pubchem_{n}_{cid}_props.json")
    if not os.path.exists(out):
        r = get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/"
                "MolecularFormula,MolecularWeight,XLogP3,HBondDonorCount,HBondAcceptorCount,"
                "TPSA,RotatableBondCount,CanonicalSMILES,IsomericSMILES,InChIKey,Charge/JSON", out)

# ---------------- AlphaFold ----------------
d = load("alphafold_P20648.json")
if d and d.get("entries"):
    url = [e for e in d["entries"] if e["modelCreatedDate"].startswith("2022")][0]["pdbUrl"]
    out = os.path.join(RAW, "alphafold_P20648_model.pdb")
    if not os.path.exists(out):
        get(url, out)
    log("AlphaFold url", url)

# ---------------- GEO search (verbatim hits; no curated conclusion is used) ----------------
queries = {
    "omeprazole": "omeprazole",
    "stomach_single_cell": "stomach single cell RNA-seq Homo sapiens[gorganism]",
    "gastric_parietal": "parietal cell",
    "atp4a_perturb": "ATP4A",
    "atp4b_perturb": "ATP4B",
    "acid_secretion": "acid secretion stomach",
}
for tag, q in queries.items():
    out = os.path.join(RAW, f"geo_search_{tag}.json")
    if not os.path.exists(out):
        r = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                params=dict(db="gds", term=q, retmax=50, retmode="json"), out=None)
        if r:
            open(out, "w").write(r.text)
            ids = r.json()["esearchresult"].get("idlist", [])
            log("GEO", tag, "count", r.json()["esearchresult"].get("count"), "ids", ids[:20])
            if ids:
                out2 = os.path.join(RAW, f"geo_summary_{tag}.json")
                if not os.path.exists(out2):
                    r2 = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                             params=dict(db="gds", id=",".join(ids), retmode="json"))
                    if r2:
                        open(out2, "w").write(r2.text)

# ---------------- gnomAD v4 (gene page aggregate counts) + ClinVar record counts ----------------
for g in ["ATP4A", "ATP4B", "ATP12A", "ATP2A2"]:
    query = """
    query($g: String!) {
      gene(gene_symbol: $g, reference_genome: GRCh38) {
        symbol gene_id
        constraint { lof { oe pLI upper upper_upper } missense { oe } syn { oe } }
      }
    }"""
    try:
        r = requests.post("https://gnomad.broadinstitute.org/api", json={"query": query, "variables": {"g": g}}, timeout=120)
        open(os.path.join(RAW, f"gnomad_{g}.json"), "w").write(r.text)
        log("gnomAD", g, r.status_code, r.text[:300])
    except Exception as e:
        log("gnomAD ERR", g, e)

for g in ["ATP4A", "ATP4B"]:
    out = os.path.join(RAW, f"clinvar_{g}.json")
    if not os.path.exists(out):
        r = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                params=dict(db="clinvar", term=f"{g}[gene]", retmax=100, retmode="json"))
        if r:
            open(out, "w").write(r.text)
            log("ClinVar", g, r.json()["esearchresult"].get("count"))

log("FETCH2_DONE")
