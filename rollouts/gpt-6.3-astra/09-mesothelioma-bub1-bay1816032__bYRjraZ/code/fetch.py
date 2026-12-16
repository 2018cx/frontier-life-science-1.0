import requests,concurrent.futures as cf,os
def get(item):
 k,u=item
 try:
  r=requests.get(u,timeout=35);print(k,r.status_code,len(r.content),flush=True)
  if r.ok: open(k,'wb').write(r.content);open('urls','a').write(k+' '+u+'\n')
 except Exception as e:print(k,str(e)[:100])
def batch(d):list(cf.ThreadPoolExecutor(12).map(get,d.items()))
if __name__=='__main__':
 batch(dict(uni='https://rest.uniprot.org/uniprotkb/O43683.json',bay='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/BAY-1816032/property/CanonicalSMILES,InChIKey/JSON',dep='https://depmap.org/portal/api/download/files',fig='https://api.figshare.com/v2/articles/27993248',pdbe='https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/O43683',geo='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE51nnn/GSE51024/matrix/GSE51024_series_matrix.txt.gz',geo2='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE4nnn/GSE4290/matrix/GSE4290_series_matrix.txt.gz',**{k:'https://files.rcsb.org/download/'+k+'.pdb' for k in ['6F7B','6F7A','5DMZ','4A1G']}))
