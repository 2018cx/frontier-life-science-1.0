from pathlib import Path
import requests, time, json, xml.etree.ElementTree as ET, gzip

raw = Path(__file__).resolve().parent / "raw"
base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
s = requests.Session()
search = json.load(open(raw / "clinvar_HAE_genes.json"))
ids = {r["uid"] for g in search.values() for r in g["records"]}
for name, q in [
    ("def", 'KLKB1[gene] AND "prekallikrein deficiency"'),
    (
        "extended",
        '(KLKB1[gene] OR F11[gene] OR F2[gene] OR F7[gene] OR F9[gene] OR F10[gene] OR F12[gene] OR KNG1[gene] OR PLG[gene] OR SERPING1[gene]) AND (angioedema OR "C1 inhibitor deficiency" OR "C1 esterase inhibitor deficiency")',
    ),
]:
    path = raw / f"search_{name}.json"
    if not path.exists():
        qdata = s.get(
            base + "esearch.fcgi",
            params=dict(db="clinvar", term=q, retmode="json", retmax=10000),
            timeout=20,
        ).json()
        path.write_text(json.dumps(qdata))
        time.sleep(0.45)
    more = json.loads(path.read_text())["esearchresult"]
    print(name, more["count"])
    ids.update(more["idlist"])
ids = sorted(ids, key=int)
print("unique", len(ids))
for i in range(0, len(ids), 45):
    batch = ids[i : i + 45]
    path = raw / f"vcv{i}.xml.gz"
    if path.exists():
        continue
    for t in range(4):
        try:
            r = s.get(
                base + "efetch.fcgi",
                params=dict(
                    db="clinvar",
                    id=",".join(batch),
                    rettype="vcv",
                    retmode="xml",
                    is_variationid="true",
                ),
                timeout=60,
            )
            r.raise_for_status()
            root = ET.fromstring(r.content)
            got = {v.get("VariationID") for v in root.findall("VariationArchive")}
            print(i, len(got), "missing", set(batch) - got)
            assert got == set(batch)
            path.write_bytes(gzip.compress(r.content))
            time.sleep(0.5)
            break
        except Exception as e:
            if t == 3:
                raise
            print(e)
            time.sleep(2 + t)
