import requests,concurrent.futures,pathlib,time
p=pathlib.Path('/app/data/raw'); u='https://ftp.ncbi.nlm.nih.gov/geo/series/'
urls={}
for n in [4302,26476,140900,282860,282861,19190]:
 g='GSE'+str(n); grp=g[:-3]+'nnn'; urls[g+'.matrix.gz']=u+grp+'/'+g+'/matrix/'+g+'_series_matrix.txt.gz'; urls[g+'.supp_index']=u+grp+'/'+g+'/suppl/'
for n in ['rs1805010','rs1801275','rs3024685','rs8832']:
 urls[n+'.json']='https://rest.ensembl.org/variation/human/'+n+'?content-type=application/json'
urls['biostudy3353.json']='https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MEXP-3353'
urls['tagc_meta']='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006862/harmonised/29273806-GCST006862-EFO_0000270.h.tsv.gz-meta.yaml'
urls['ukb_index']='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90014001-GCST90015000/GCST90014325/harmonised/'
def dl(x):
 n,u=x
 for i in range(2):
  try:
   r=requests.get(u,timeout=15);print(n,r.status_code,len(r.content),flush=True);r.raise_for_status();(p/n).write_bytes(r.content);break
  except Exception as e: print(n,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(8) as ex: list(ex.map(dl,urls.items()))
