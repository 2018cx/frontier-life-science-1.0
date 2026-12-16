import gzip,re,json
p='/app/data/raw/geo/GSE294021_family.soft.gz'
samples=[]; cur=None
with gzip.open(p,'rt') as f:
 for line in f:
  line=line.rstrip('\n')
  if line.startswith('^SAMPLE = '):
   if cur:samples.append(cur)
   cur={'gsm':line.split('=')[1].strip()}
  elif cur and line.startswith('!Sample_'):
   k,v=line.split('=',1); k=k.strip(); v=v.strip()
   cur.setdefault(k,[]).append(v)
 if cur:samples.append(cur)
for s in samples:
 print(s['gsm'],s.get('!Sample_title',[''])[0],s.get('!Sample_description',[]))
json.dump(samples,open('/app/data/raw/geo/GSE294021_samples.json','w'),indent=1)
