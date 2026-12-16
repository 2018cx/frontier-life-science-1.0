import concurrent.futures as cf
from pathlib import Path
import requests
A=Path(__file__).parent
cb='https://www.cbioportal.org/api/'
s='brca_tcga_pan_can_atlas_2018'
geo='https://ftp.ncbi.nlm.nih.gov/geo/series/'
urls={'tcga_profiles.json':cb+f'studies/{s}/molecular-profiles', 'tcga_samples.json':cb+f'studies/{s}/samples',
      **{f'tcga_{p}.json':cb+f'molecular-profiles/{s}_{p}/molecular-data?entrezGeneId=2064&sampleListId={s}_all' for p in ['rna_seq_v2_mrna','gistic','rppa']},
      'GSE50948.txt.gz':geo+'GSE50nnn/GSE50948/matrix/GSE50948_series_matrix.txt.gz',
      'GSE130788.txt.gz':geo+'GSE130nnn/GSE130788/matrix/GSE130788_series_matrix.txt.gz',
      'GSM1232992.txt':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1232992&targ=self&form=text&view=brief',
      '1n8z-sf.cif':'https://www.ebi.ac.uk/pdbe/entry-files/download/r1n8zsf.ent',
      'HER2.fasta':'https://rest.uniprot.org/uniprotkb/P04626.fasta',
      'gpl10379.txt':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10379&targ=self&form=text&view=brief',
      'dep_24q2.json':'https://api.figshare.com/v2/articles/25880521',
      'dep_22q2.json':'https://api.figshare.com/v2/articles/19700056',
      'dep_24q4.json':'https://api.figshare.com/v2/articles/27993248'}
def fetch(item):
 name,url=item
 try:
  r=requests.get(url,timeout=(15,120)); print(name,r.status_code,len(r.content),flush=True)
  if r.ok and r.content: (A/name).write_bytes(r.content)
 except requests.RequestException as e: print(name,e,flush=True)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(max_workers=15) as e: list(e.map(fetch,urls.items()))
