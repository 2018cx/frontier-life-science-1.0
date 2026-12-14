import json, time, urllib.request
rsids = {"V30M":"rs28933979","T60A":"rs121918070","L55P":"rs121918079","S52R":"rs121918075"}
out={}
for name, rs in rsids.items():
    url=f"https://rest.ensembl.org/vep/human/id/{rs}?content-type=application/json;pops=1"
    for attempt in range(4):
        try:
            req=urllib.request.Request(url, headers={"User-Agent":"er/1.0"})
            d=json.loads(urllib.request.urlopen(req, timeout=90).read())[0]
            tc=[t for t in d.get("transcript_consequences",[]) if t.get("gene_symbol")=="TTR"]
            aa=tc[0].get("amino_acids") if tc else None
            for c in d.get("colocated_variants",[]):
                if c.get("id")==rs and "frequencies" in c:
                    fr=c["frequencies"]
                    alt=[a for a in fr if a!="G" or rs!="rs76992529"]
                    # pick alt allele (second allele in allele_string)
                    altallele=c["allele_string"].split("/")[1]
                    f=fr[altallele]
                    out[name]={"rsid":rs,"amino_acids":aa,"clin":c.get("clin_sig"),
                               "gnomad_exome_AFR":f.get("gnomade_afr"),"gnomad_exome_NFE":f.get("gnomade_nfe"),
                               "gnomad_exome_global":f.get("gnomade"),"gnomad_genome_AFR":f.get("gnomadg_afr"),
                               "gnomad_genome_global":f.get("gnomadg")}
                    break
            break
        except Exception as e:
            print("retry", name, e); time.sleep(4+3*attempt)
    time.sleep(2)
json.dump(out, open("/app/analysis/results/gnomad_variant_freqs.json","w"), indent=1)
print(json.dumps(out, indent=1))
