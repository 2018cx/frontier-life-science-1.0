import json, collections
AA3={'A':'Ala','R':'Arg','N':'Asn','D':'Asp','C':'Cys','E':'Glu','Q':'Gln','G':'Gly','H':'His','I':'Ile','L':'Leu','K':'Lys','M':'Met','F':'Phe','P':'Pro','S':'Ser','T':'Thr','W':'Trp','Y':'Tyr','V':'Val'}
def parse(path, label):
    rows=[]
    for rec in json.load(open(path)):
        rsid=rec.get('input')
        for t in rec.get('transcript_consequences',[]):
            if t.get('gene_symbol')=='TTR' and 'missense_variant' in (t.get('consequence_terms') or []):
                pos=t.get('protein_start'); aa=t.get('amino_acids','')
                if pos and '/' in aa:
                    ref,alt=aa.split('/')
                    hgvsp=f"p.{AA3.get(ref,ref)}{pos}{AA3.get(alt,alt)}"
                    rows.append((rsid,hgvsp,pos,pos-20,label,t.get('polyphen_prediction'),t.get('sift_prediction')))
                break
    return rows
plp=parse('/app/analysis/data/vep_plp.json','P/LP')
ben=parse('/app/analysis/data/vep_ben.json','B/LB')
with open('/app/analysis/results/ttr_clinvar_variants.tsv','w') as f:
    f.write("rsid\thgvsp\tuniprot_pos\tmature_pos\tclass\tpolyphen\tsift\n")
    for r in sorted(plp+ben,key=lambda x:(x[4],x[2])): f.write("\t".join(map(lambda z:'' if z is None else str(z),r))+"\n")
print("P/LP missense:", len(plp), "unique mature pos:", len({r[3] for r in plp}))
print("B/LB missense:", len(ben), "unique mature pos:", len({r[3] for r in ben}))
print("\nP/LP mature positions:", sorted({r[3] for r in plp}))
print("\nB/LB mature positions:", sorted({r[3] for r in ben}))
print("\nKey variants check:")
for r in plp+ben:
    if r[3] in (30,55,60,122,52,38): print(" ", r)
