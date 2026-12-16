import net,requests,json,re,time
base='https://pubchem.ncbi.nlm.nih.gov/rest/pug'
def get(url):
 for k in range(5):
  try:
   r=requests.get(url,timeout=90)
   if r.status_code==200:return r.json()
  except Exception: pass
  time.sleep(2)
 return None
outs={}
for gene in ['ADRB1','ADRB2']:
 j=get(f'{base}/assay/target/genesymbol/{gene}/aids/JSON'); aids=[int(x) for x in j['IdentifierList']['AID']]
 print(gene,len(aids))
 rows=[]
 for i in range(0,len(aids),100):
  chunk=aids[i:i+100]
  j=get(f'{base}/assay/aid/{",".join(map(str,chunk))}/summary/JSON')
  if not j: continue
  for x in j.get('AssaySummaries',{}).get('AssaySummary',[]):
   rows.append({'aid':x.get('AID'),'name':x.get('Name'),'source':x.get('SourceName'),'desc':(x.get('Description') or [''])[0]})
 print('got',len(rows))
 pat=re.compile(r'agonist|antagonist|cAMP|adenylyl|binding|affinity|potency|selectiv|relax',re.I)
 sel=[x for x in rows if pat.search(x['name'] or '')]
 # prioritize human / cell-based / qHTS / ADRB exact
 sel=sorted(sel,key=lambda x:(0 if re.search(r'qHTS|human|HEK|CHO|cell-based',x['name'] or '',re.I) else 1,x['aid']))
 print('selected',len(sel))
 for x in sel[:100]: print(x['aid'],x['name'])
 outs[gene]=rows
open('/app/data/pubchem_target_assays.json','w').write(json.dumps(outs,indent=2))
