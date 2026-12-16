"""Download public raw data used by the analysis.

The container's default DNS resolver is unavailable; netutil patches requests
to use the reachable host resolver.  Every URL and file checksum is recorded in
data_manifest.json by this script.
"""
import hashlib, json, os, sys, time
import requests
import netutil  # noqa: F401  (patches DNS)

OUT = "/app/data"
os.makedirs(OUT, exist_ok=True)
URLS = {
    "clinvar_variant_summary.txt.gz": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz",
    "gnomad.v4.1.constraint_metrics.tsv": "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv",
    "gtex_gene_median_tpm.gct.gz": "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",
    "uniprot_P12883.json": "https://rest.uniprot.org/uniprotkb/P12883.json",
    "pubchem_mavacamten.sdf": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/117761397/SDF",
    "uniprot_Q9BE39.json": "https://rest.uniprot.org/uniprotkb/Q9BE39.json",
    "pubchem_mavacamten_properties.json": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mavacamten/property/CanonicalSMILES,ConnectivitySMILES,InChI,InChIKey,IUPACName,MolecularFormula,MolecularWeight,ExactMass,HeavyAtomCount,RotatableBondCount,HBondDonorCount,HBondAcceptorCount/JSON",
}

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def download(name, url):
    path = os.path.join(OUT, name)
    if os.path.exists(path) and os.path.getsize(path) > 0:
        print("exists", name, os.path.getsize(path), flush=True)
        return path
    print("downloading", name, url, flush=True)
    t = time.time()
    with requests.get(url, stream=True, timeout=(30, 300)) as r:
        r.raise_for_status()
        tmp = path + ".part"
        n = 0
        with open(tmp, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                if chunk:
                    f.write(chunk); n += len(chunk)
        os.replace(tmp, path)
    print("done", name, n, "bytes", round(time.time()-t, 1), "s", flush=True)
    return path

if __name__ == "__main__":
    manifest = {}
    for name, url in URLS.items():
        try:
            p = download(name, url)
            manifest[name] = {"url": url, "bytes": os.path.getsize(p), "sha256": sha256(p)}
        except Exception as e:
            print("FAILED", name, repr(e), flush=True)
            manifest[name] = {"url": url, "error": repr(e)}
    with open(os.path.join(OUT, "data_manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2)
    print(json.dumps(manifest, indent=2))
