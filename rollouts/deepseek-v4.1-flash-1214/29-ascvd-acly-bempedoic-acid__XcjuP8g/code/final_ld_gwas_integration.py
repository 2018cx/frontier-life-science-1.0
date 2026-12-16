import json,gzip,math
# Inspect exact matching coordinates between gene eQTL and CAD/LDL GWAS by rsid, accounting manifest build
# LDL GWAS region is GRCh38 (we fetched via tabix; rsids directly match GTEx). CAD file manifest says GRCh38 but positions seem hg19.
# Map GTEx eQTL rsids to CAD GRCh38 coords via Ensembl, then compare coordinates with known CAD file rows, quantify overlap
import requests,sys; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json'))
# Use all unique rsids among ACLY eQTL
rsids=sorted({x['snpId'] for x in eq})
# Ensembl POST variation human to map IDs in batches of 200 (get GRCh38 mappings)
mapped={}
for i in range(0,len(rsids),200):
 try:
  r=requests.post('https://rest.ensembl.org/variation/human',headers={'Content-Type':'application/json','Accept':'application/json'},json={'ids':rsids[i:i+200]},timeout=120)
  print('batch',i,r.status_code,len(r.content))
  if r.status_code==200:
   for rs,v in r.json().items():
    ms=[z for z in v.get('mappings',[]) if z.get('assembly_name')=='GRCh38']
    if ms: mapped[rs]=ms[0]['start']
 except Exception as e: print('err',type(e).__name__)
print('mapped',len(mapped))
open('/app/data/raw/gtex_acly_eqtl_rsid_grch38pos.json','w').write(json.dumps(mapped))
# CAD/BMI table rows in same coords by file: report overlap
def readrows(p,lo,hi):
 out={}
 if p.endswith('.gz'):
  f=gzip.open(p,'rt')
 else:f=open(p)
 with f:
  h=f.readline().rstrip().split('\t')
  for l in f:
   d=dict(zip(h,l.rstrip().split('\t')))
   try:
    if d.get('chromosome')=='17' and lo<=int(d['base_pair_location'])<=hi: out[int(d['base_pair_location'])]=d
   except:pass
 return out
cad=readrows('/app/data/raw/gwas/GCST90081466.tsv.gz',41850000,41950000)
ldl=readrows('/app/data/raw/gwas/GCST90018961_acly_region.tsv',41850000,41950000)
print('CAD rows',len(cad),'LDL rows',len(ldl),'eQTL positions overlap CAD',len(set(mapped.values())&set(cad)),'overlap LDL',len(set(mapped.values())&set(ldl)))
# For exact matching positions, show best CAD and LDL p and eQTL lead
for name,tab in [('CAD',cad),('LDL',ldl)]:
 ov=sorted(set(mapped.values())&set(tab),key=lambda p:min(x['pValue'] for x in eq if int(x['variantId'].split('_')[1])==p) if any(int(x['variantId'].split('_')[1])==p for x in eq) else 1)
 print(name,'overlaps',len(ov),'examples',[(p,tab[p]['p_value']) for p in ov[:5]])
