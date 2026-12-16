"""Target identity and domain annotation from UniProt (sequence, feature ranges)."""
import json
import pathlib

from common import RAW, http_get, log

UNIPROT = "https://rest.uniprot.org/uniprotkb"


def fetch_target(gene, organism_id="9606"):
    """Resolve the reviewed human entry for `gene` by gene name (no hard-coded accession)."""
    q = f"(gene_exact:{gene}) AND (organism_id:{organism_id}) AND (reviewed:true)"
    dest = RAW / f"uniprot_{gene}_search.json"
    r = http_get(f"{UNIPROT}/search", dest=dest, params={"query": q, "format": "json", "size": 5})
    results = r.json()["results"]
    genes = [e.get("genes", [{}])[0].get("geneName", {}).get("value") for e in results]
    log(f"UniProt search for {gene}: {[e['primaryAccession'] for e in results]} genes={genes}")
    entry = [e for e in results if genes[results.index(e)] == gene]
    if len(entry) != 1:
        raise RuntimeError(f"expected exactly one reviewed {gene} entry, got {genes}")
    acc = entry[0]["primaryAccession"]
    fasta = http_get(f"{UNIPROT}/{acc}.fasta", dest=RAW / f"uniprot_{acc}.fasta").text
    http_get(f"{UNIPROT}/{acc}.json", dest=RAW / f"uniprot_{acc}.json")
    return load_target(acc)


def load_target(acc):
    entry = json.load(open(RAW / f"uniprot_{acc}.json"))
    seq = entry["sequence"]["value"]
    domains = []
    for f in entry.get("features", []):
        if f.get("type") == "Domain":
            domains.append({"start": f["location"]["start"]["value"],
                            "end": f["location"]["end"]["value"],
                            "name": f.get("description", "")})
    name = entry.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value")
    return {"accession": acc, "protein_name": name, "sequence": seq,
            "length": entry["sequence"]["length"], "domains": domains,
            "genes": [g.get("geneName", {}).get("value") for g in entry.get("genes", [])]}


def region_of_interest(domains, pattern=("motor", "head")):
    """Union of annotated domain ranges whose description matches the pattern."""
    out = []
    for d in domains:
        if any(p in d["name"].lower() for p in pattern):
            out.append(d)
    return out


def in_any(pos, ranges):
    return any(r["start"] <= pos <= r["end"] for r in ranges)
