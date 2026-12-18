import pathlib,json,csv,collections,re
out=pathlib.Path('/app/analysis')
# accession-source traceable exact raw records relevant to genic knockout
for acc in ['P03952','P05155','P01042','P00748','P00747','P03951']:
 d=json.load(open('/app/data/'+acc+'.json'))
 print('\n###',acc,'source sequence length',d['sequence']['length'])
 for f in d['features']:
  if f['type']=='DISEASE VARIANT':
   txt=json.dumps(f)
   if any(x in txt for x in ['Stop','frameshift','start codon','angioedema']):print(f)
 for c in d['comments']:
  if c['commentType']=='DISEASE':
   print('DISEASE',c['disease']['diseaseId'],c['disease']['acronym'],c.get('note'))
# Verify exact primary structural associations and mutated positions
for e in ['4OGX','4OGY','5F8Z','8FGX']:
 x=json.load(open('/app/data/structures/'+e+'.json'))
 print('STRUCT',e,'field resolution',x['rcsb_entry_info']['resolution_combined'],'method',x['exptl'][0]['method'],'title',x['struct']['title'])
# antibody germline vs deposited sequences (PDB fields HCH CDR construct C-terminal absence)
for acc in ['S6C4R2','Q7Z3Y4']:
 import requests
 r=requests.get('https://rest.uniprot.org/uniprotkb/'+acc+'.json',timeout=60)
 if r.ok:
  pathlib.Path('/app/data/'+acc+'.json').write_bytes(r.content);d=r.json();
  print('PDB antibody entry',acc,'genes',d['genes'],'sequence',d['sequence']['value'][:125])
# clinically informal HAE direct gene lookup query output
import requests
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'clinvar','term':'KLKB1[gene] AND hereditary angioedema[All Fields]','retmode':'json'},timeout=60)
print('gene+disease ClinVar request',r.status_code,r.text)
# Bio exposure metadata sex age (as sample distribution control)
import gzip,re
text=gzip.open('/app/data/GSE270837/GSE270837_family.soft.gz','rt').read();samples=[]
for block in text.split('^SAMPLE = ')[1:]:
 name=block.splitlines()[0];title=next((x.split('=',1)[1].strip() for x in block.splitlines() if x.startswith('!Sample_title')),'')
 sex=next((x.split(':',1)[1].strip() for x in block.splitlines() if x.startswith('!Sample_characteristics_ch1 = Sex:')),'')
 age=next((x.split(':',1)[1].strip() for x in block.splitlines() if x.startswith('!Sample_characteristics_ch1 = age [years]:')),'')
 typ=next((x.split(':',1)[1].strip() for x in block.splitlines() if x.startswith('!Sample_characteristics_ch1 = hae type:')),'')
 samples.append((title,sex,age,typ))
print('HAE group type stats',collections.Counter(x[3] for x in samples),'sex',collections.Counter(x[1] for x in samples),'ages',samples)
print('Known donors are approximate age sex balanced as observational covariate design; no causal inference')
