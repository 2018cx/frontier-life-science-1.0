import pysam, pandas as pd,numpy as np,concurrent.futures as cf
from pathlib import Path
from meta import base
traits=['J10_ASTHMA_EXMORE','ALLERG_ASTHMA','NONALLERG_ASTHMA_EXMORE','ASTHMA_CHILD_EXMORE','ASTHMA_EOSINOPHIL_SUGG','ASTHMA_MIXED_EXMORE']
def get(tr):
 u='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_'+tr+'.gz';f=Path('tables')/(tr+'.tsv')
 if not f.exists():
  t=pysam.TabixFile(u,index=u+'.tbi');print(t.header[0]);f.write_text(t.header[0]+'\n'+'\n'.join(t.fetch('16',27089999,27590000))+'\n');t.close()
 d=pd.read_table(f);d=d[d.rsids.isin(['rs144651842','rs3024560','rs1805010','rs1801275'])].copy();d['OR']=np.exp(d.beta);d['lower']=np.exp(d.beta-1.96*d.sebeta);d['upper']=np.exp(d.beta+1.96*d.sebeta);d['trait']=tr;return d
if __name__=='__main__':
 with cf.ThreadPoolExecutor(4) as ex:d=pd.concat(ex.map(get,traits))
 print(d[['trait','rsids','pos','ref','alt','af_alt','beta','sebeta','OR','lower','upper','pval']].to_string(index=False));d.to_csv('tables/odds.tsv',sep='\t',index=False)
 from Bio.Seq import Seq
 import json
 for n in ['A','G']:
  v=json.load(open(base/f'vep{n}.json'))[0];print(v['start'],v['allele_string'],[(x.get('codons'),x.get('protein_start'),x.get('variant_allele'),x['consequence_terms']) for x in v['transcript_consequences'] if x['transcript_id']=='ENST00000395762'])
 s=Seq((base/'IL4R.cds').read_text().strip());print(str(s.translate())[71:94],str((s[:243]+'A'+s[244:]).translate())[71:94]);print('is canonical',str(s.translate())[:-1]==''.join((base/'P24394.fasta').read_text().splitlines()[1:]))
