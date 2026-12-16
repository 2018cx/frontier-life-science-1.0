#!/usr/bin/env python3
"""Download raw primary data for the PKLR / mitapivat analysis.

Every file is stored unmodified under /app/data/raw/<source>/.
Only primary records are fetched (sequences, variation records, structures,
chemical structures, expression matrices).  No curated target/drug databases.
"""
import sys, os, time, json
import requests

RAW = "/app/data/raw"
UA = {"User-Agent": "pkdr-analysis/1.0 (reproducible data fetch)"}

def save(src, name, content, binary=False):
    d = os.path.join(RAW, src); os.makedirs(d, exist_ok=True)
    p = os.path.join(d, name)
    with open(p, "wb") as f:
        f.write(content if binary else content.encode())
    print(f"saved {p} ({os.path.getsize(p)} bytes)", flush=True)
    return p

def get(url, **kw):
    kw.setdefault("timeout", 120)
    for i in range(5):
        try:
            r = requests.get(url, headers=UA, **kw)
            if r.status_code == 200:
                return r
            print("HTTP", r.status_code, url, r.text[:200])
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(5 * (i + 1)); continue
            r.raise_for_status()
        except Exception as e:
            print("retry", i, type(e).__name__, e); time.sleep(5 * (i + 1))
    raise RuntimeError("failed " + url)

def post(url, **kw):
    kw.setdefault("timeout", 300)
    for i in range(5):
        try:
            r = requests.post(url, headers=UA, **kw)
            if r.status_code == 200:
                return r
            print("HTTP", r.status_code, r.text[:300]); time.sleep(5 * (i + 1))
        except Exception as e:
            print("retry", i, type(e).__name__, e); time.sleep(5 * (i + 1))
    raise RuntimeError("failed " + url)

# ---------------------------------------------------------------- sequences
def uniprot():
    for acc in ["P30613", "P14618"]:
        r = get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"); save("uniprot", f"{acc}.fasta", r.text)
    for acc in ["P30613", "P14618"]:
        r = get(f"https://rest.uniprot.org/uniprotkb/{acc}.json"); save("uniprot", f"{acc}.json", r.text)
    q = ("https://rest.uniprot.org/uniprotkb/stream?compressed=false&format=fasta&query="
         "(gene_exact:PKLR)%20AND%20(reviewed:true)")
    r = get(q); save("uniprot", "PKLR_reviewed_all_species.fasta", r.text)

def ensembl():
    r = get("https://rest.ensembl.org/lookup/symbol/homo_sapiens/PKLR?expand=1;content-type=application/json")
    save("ensembl", "lookup_symbol_PKLR.json", r.text)
    g = r.json()
    ct = [t for t in g["Transcript"] if t.get("is_canonical")][0]["id"]
    for typ in ["cdna", "cds", "protein"]:
        r = get(f"https://rest.ensembl.org/sequence/id/{ct}?type={typ};content-type=application/json"); save("ensembl", f"{ct}_{typ}.json", r.text)
    for sym in ["PKM", "HK1", "ALDOA", "GPI", "TPI1", "PGK1", "PFKL", "ENO1", "LDHA", "G6PD", "SLC4A1", "EPB42", "ANK1", "SPTA1", "HBB", "BPGM", "SLC2A1", "FECH"]:
        r = get(f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{sym}?content-type=application/json"); save("ensembl", f"lookup_{sym}.json", r.text)

# ---------------------------------------------------------------- ClinVar
def clinvar():
    b = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
    term = 'PKLR[gene] AND "Homo sapiens"[orgn] AND (clinsig_pathogenic[all] OR clinsig_likely_pathogenic[all] OR clinsig_benign[all] OR clinsig_likely_benign[all] OR clinsig_uncertain[all] OR clinsig_conflicting[all] OR clinsig_not_provided[all] OR clinsig_drug_response[all] OR clinsig_other[all] OR clinsig_protective[all] OR clinsig_risk_factor[all] OR clinsig_affects[all] OR clinsig_association[all])'
    r = get(b + "/esearch.fcgi", params=dict(db="clinvar", term=term, retmax=0, retmode="json")); save("clinvar", "esearch_count.json", r.text)
    r = get(b + "/esearch.fcgi", params=dict(db="clinvar", term=term, retmax=10000, retmode="json")); save("clinvar", "esearch_ids.json", r.text)
    ids = r.json()["esearchresult"]["idlist"]
    for i in range(0, len(ids), 500):
        r = get(b + "/efetch.fcgi", params=dict(db="clinvar", id=",".join(ids[i:i + 500]), rettype="vcv", retmode="xml"), timeout=600)
        save("clinvar", f"clinvar_vcv_{i//500:03d}.xml", r.text)

# ---------------------------------------------------------------- gnomAD
GNOMAD = "https://gnomad.broadinstitute.org/api"
def gnomad():
    for ds, genome in [("gnomad_r2_1_1", "GRCh37"), ("gnomad_r4", "GRCh38")]:
        for gid, sym in [("ENSG00000143627", "PKLR"), ("ENSG00000067225", "PKM")]:
            q = '{ gene(gene_id:"%s", reference_genome:%s) { symbol gene_id canonical_transcript_id constraint { pLi pli missense_z_score synonymous_z_score lof_z_score missense_constraint_grp lof } } }' % (gid, genome)
            r = post(GNOMAD, json={"query": q}); save("gnomad", f"constraint_{sym}_{ds}.json", r.text)
    for gid, sym in [("ENSG00000143627", "PKLR"), ("ENSG00000067225", "PKM")]:
        q = '{ gene(gene_id:"%s", reference_genome:GRCh37) { variants(dataset: gnomad_r2_1_1) { variant_id consequence genomes { ac an af } exomes { ac an af } } } }' % gid
        r = post(GNOMAD, json={"query": q}); save("gnomad", f"variants_{sym}_r2_1_1.json", r.text)
    url = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv.gz"
    r = get(url, timeout=900); save("gnomad", "gnomad.v4.1.constraint_metrics.tsv.gz", r.content, binary=True)

# ---------------------------------------------------------------- structures
def rcsb():
    seq = "".join(l.strip() for l in open(os.path.join(RAW, "uniprot", "P30613.fasta")) if not l.startswith(">"))
    q = {"query": {"type": "terminal", "service": "sequence", "parameters": {"evalue_cutoff": 1e-5, "identity_cutoff": 0.9, "sequence_type": "protein", "value": seq}},
         "return_type": "polymer_entity", "request_options": {"paginate": {"start": 0, "rows": 100}, "results_content_type": ["experimental"]}}
    r = post("https://search.rcsb.org/rcsbsearch/v2/query", json=q); save("rcsb", "sequence_search_P30613.json", r.text)
    ids = [h["identifier"] for h in r.json()["result_set"]]
    save("rcsb", "entity_ids.json", json.dumps(ids))
    for i in range(0, len(ids), 50):
        r = post("https://data.rcsb.org/rest/v1/core/polymer_entity/", json=ids[i:i + 50]); save("rcsb", f"polymer_entity_{i//50:02d}.json", r.text)
    entries = sorted({e.split("_")[0] for e in ids})
    for i in range(0, len(entries), 50):
        r = post("https://data.rcsb.org/rest/v1/core/entry/", json=entries[i:i + 50]); save("rcsb", f"entry_{i//50:02d}.json", r.text)
        r = post("https://data.rcsb.org/rest/v1/core/assembly/", json=entries[i:i + 50]); save("rcsb", f"assembly_{i//50:02d}.json", r.text)
    with open(os.path.join(RAW, "rcsb", "entry_list.txt"), "w") as f: f.write("\n".join(entries))
    for e in entries:
        r = get(f"https://files.rcsb.org/download/{e}.cif.gz"); save("rcsb", f"cif/{e}.cif.gz", r.content, binary=True)

def pubchem():
    for nm in ["mitapivat", "AG-348", "AG348"]:
        r = get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{nm}/cids/JSON"); save("pubchem", f"name_lookup_{nm}.json", r.text)
        for cid in r.json()["IdentifierList"]["CID"]:
            r = get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/record/SDF/?record_type=3d"); save("pubchem", f"cid_{cid}_3d.sdf", r.text)
            r = get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/InChI,InChIKey,MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount/JSON"); save("pubchem", f"cid_{cid}_props.json", r.text)

def geo():
    b = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
    for term, tag in [('erythroid[Title] AND "Homo sapiens"[Organism] AND gse[Entry Type]', "erythroid_title"),
                      ("PKLR[All Fields] AND gse[Entry Type]", "PKLR"),
                      ("erythroid differentiation[Title] AND gse[Entry Type]", "erythroid_diff_title"),
                      ("reticulocyte[Title] AND gse[Entry Type]", "reticulocyte")]:
        r = get(b + "/esearch.fcgi", params=dict(db="gds", term=term, retmax=300, retmode="json")); save("geo", f"esearch_{tag}.json", r.text)
        r = get(b + "/esummary.fcgi", params=dict(db="gds", id=",".join(r.json()["esearchresult"]["idlist"][:300]), retmode="json")); save("geo", f"esummary_{tag}.json", r.text)

def hpa():
    for name in ["rna_single_cell_type.tsv.zip", "rna_tissue_consensus.tsv.zip", "rna_blood_cell.tsv.zip"]:
        try:
            r = get("https://www.proteinatlas.org/download/" + name, timeout=900); save("hpa", name, r.content, binary=True)
        except Exception as e:
            print("hpa fail", name, e)

def gtex_median():
    r = get("https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz", timeout=900)
    save("gtex", "GTEx_v8_gene_median_tpm.gct.gz", r.content, binary=True)

if __name__ == "__main__":
    for name in sys.argv[1:]:
        globals()[name]()
