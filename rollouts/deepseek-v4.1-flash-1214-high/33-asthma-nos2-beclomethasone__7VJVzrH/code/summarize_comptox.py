import json,re
for name,label in [('beclomethasone','de-esterified steroid'),('bdp','dipropionate prodrug'),('b17mp','17-monopropionate')]:
 x=json.load(open(f'/app/analysis/comptox_{name}.json'))
 arr=x['summary'].get('_embedded',{}).get('Bioactivity',[])
 pat=r'(?i)(NOS2?|\biNOS\b|nitric oxide synthase|nitric oxide)'
 hits=[z for z in arr if re.search(pat,json.dumps(z))]
 print(label,name,'summary endpoints',len(arr),'NOS-related endpoints',len(hits))
 if hits:
  for z in hits: print(' ',z.get('assayName'),z.get('assayComponentEndpNm'))
