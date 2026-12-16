import csv, pathlib
p=pathlib.Path('data/raw'); ids={'ACH-000012','ACH-000030'}
for name in ['CRISPRGeneEffect.csv','CRISPRGeneEffectUncorrected.csv']:
 f=p/name
 if not f.exists(): f=p/(name+'.tmp')
 with f.open() as g:
  it=csv.reader(g); h=next(it); j=[h.index(x) for x in ('EGFR (1956)','PSMB2 (5690)','ABCG8 (64241)')]; n=0
  for v in it:
   if len(v)==len(h) and v[0] in ids:
    print(name,v[0],*[v[k] for k in j]);n+=1
    if n==len(ids):break
 assert n==len(ids)
