import gzip, csv, json
from collections import Counter
want={"SLC5A2":[], "SLC5A1":[]}
with gzip.open("variant_summary.txt.gz","rt",encoding="utf-8",errors="replace") as f:
    rdr=csv.DictReader(f, delimiter="\t")
    for row in rdr:
        sym=row.get("GeneSymbol","")
        if sym in want:
            want[sym].append({k:row.get(k,"") for k in
                ["AlleleID","Name","GeneID","ClinicalSignificance","PhenotypeList","Type",
                 "Assembly","Chromosome","StartVCF","StopVCF","ReferenceAllele","AlternateAllele",
                 "ProteinChange","Description","Origin","ReviewStatus","NumberSubmitters","RCVaccessions"]})
json.dump(want, open("clinvar_filtered.json","w"), indent=1)
for sym,rows in want.items():
    print("="*70, sym, "rows (all assemblies):", len(rows))
    grch38=[r for r in rows if r["Assembly"]=="GRCh38"]
    print("GRCh38 rows:", len(grch38), "GeneID:", Counter(r["GeneID"] for r in rows).most_common(2))
    sig=Counter(r["ClinicalSignificance"] for r in grch38)
    print("significance:", sig.most_common(12))
    phen=Counter()
    for r in grch38:
        for ph in r["PhenotypeList"].split(";"):
            ph=ph.strip()
            if ph: phen[ph]+=1
    print("phenotypes:", phen.most_common(12))
    types=Counter(r["Type"] for r in grch38)
    print("variant types:", types.most_common(8))
