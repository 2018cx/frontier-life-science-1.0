import sys,urllib.request,time
sys.path.insert(0,'/app/analysis'); import netfetch
u='https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv'
r=urllib.request.urlopen(urllib.request.Request(u),timeout=120)
f=open('/app/analysis/gnomad_v4.1_GLA_constraint.tsv','w')
n=0; head=False
for raw in r:
 s=raw.decode()
 if not head: f.write(s); print(s[:500]); head=True
 elif s.startswith('GLA\t') or '\tGLA\t' in s or 'ENSG00000102393' in s:
  f.write(s); n+=1
f.close(); print('GLA rows',n)
