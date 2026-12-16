"""Step 1: download raw data into /app/data/raw.

Sources (raw records only; no curated mechanism / association pages are consulted):
  UniProt REST : PA protein sequences, influenza A (taxid 11320) and B (taxid 11520)
  PubChem PUG  : baloxavir marboxil / baloxavir acid identity records and 3-D SDF
  RCSB PDB     : mmCIF coordinate files (located with the structural search index; the
                 ligand identity is re-derived from the chem_comp block in step 3)
"""
import os, time, requests

RAW = "/app/data/raw"
os.makedirs(RAW, exist_ok=True)
S = requests.Session()


def get(url, out, params=None, tries=5):
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return out
    for i in range(tries):
        try:
            r = S.get(url, params=params, timeout=120)
            if r.status_code == 200:
                open(out, "wb").write(r.content)
                print(out, len(r.content), "bytes")
                return out
            print("HTTP", r.status_code, url, r.text[:200])
        except Exception as e:
            print("ERR", type(e).__name__, str(e)[:120], url)
        time.sleep(10 * (i + 1))
    raise SystemExit(f"could not download {url}")


if __name__ == "__main__":
    for taxid, tag in [("11320", "A"), ("11520", "B")]:
        for rev, sub in [(True, "rev"), (False, "all")]:
            q = f"(gene_name:PA) AND (organism_id:{taxid})" + (" AND (reviewed:true)" if rev else "")
            get("https://rest.uniprot.org/uniprotkb/search", f"{RAW}/PA_{tag}_{sub}.fasta",
                dict(query=q, format="fasta", size=500))
            get("https://rest.uniprot.org/uniprotkb/search", f"{RAW}/PA_{tag}_{sub}.json",
                dict(query=q, format="json", fields="accession,sequence,ft_domain,ft_region,ft_variant,xref_pdb", size=500))
    for name in ("baloxavir%20marboxil", "baloxavir%20acid"):
        get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/"
            "CanonicalSMILES,IsomericSMILES,InChIKey,MolecularFormula,MolecularWeight/JSON",
            f"{RAW}/{name.replace('%20','_')}_props.json")
    get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/baloxavir%20acid/SDF?record_type=3d",
        f"{RAW}/baloxavir_acid_3d.sdf")
    q = {"query": {"type": "terminal", "service": "full_text", "parameters": {"value": "influenza PA endonuclease"}},
         "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 100}}}
    r = S.post("https://search.rcsb.org/rcsbsearch/v2/query", json=q, timeout=120)
    open(f"{RAW}/pdb_search.json", "w").write(r.text)
    ids = [h["identifier"] for h in r.json().get("result_set", [])]
    open(f"{RAW}/pdb_ids.txt", "w").write("\n".join(ids))
    for pid in ids:
        get(f"https://files.rcsb.org/download/{pid}.cif", f"{RAW}/{pid}.cif")
    print("downloaded", len(ids), "PDB entries")
