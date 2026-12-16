import sys,json,time
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
ids=sys.argv[2:];out=sys.argv[1];res={}
for rs in ids:
 for i in range(6):
  try:
   r=requests.get(f'https://rest.ensembl.org/vep/human/id/{rs}',params={'content-type':'application/json','mane':1,'numbers':1,'hgvs':1},timeout=120)
   r.raise_for_status();res[rs]=r.json();break
  except Exception as e: print(rs,type(e).__name__,str(e)[:150]);time.sleep(2+i)
json.dump(res,open(out,'w'),indent=1)
for rs,x in res.items():
 print('\n',rs,x.get('most_severe_consequence'),x.get('assembly_name'),x.get('seq_region_name'),x.get('start'))
 for tc in x.get('transcript_consequences',[]):
  if tc.get('gene_symbol')=='IL4R' or tc.get('gene_id')=='ENSG00000077238':
   print(tc.get('transcript_id'),tc.get('consequence_terms'),tc.get('exon'),tc.get('intron'),tc.get('protein_start'),tc.get('amino_acids'),tc.get('codons'),tc.get('sift_prediction'),tc.get('polyphen_prediction'))
