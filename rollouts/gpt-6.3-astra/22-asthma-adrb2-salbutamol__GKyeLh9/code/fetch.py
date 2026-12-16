import concurrent.futures as cf, subprocess as sp, os
urls={p+'.pdb':'https://files.rcsb.org/download/'+p+'.pdb' for p in ['7DHI','7DHR','3SN6','2RH1','7DHS','7DHG','7DHE','7DHF','7DHJ']}
for g in ['GSE58434','GSE129665','GSE165934','GSE201955','GSE52778','GSE131092','GSE30806','GSE38003','GSE63383','GSE137268','GSE145013']:
 urls[g+'.gz']=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz'
urls.update({'beta1':'https://rest.uniprot.org/uniprotkb/P08588.fasta','beta2':'https://rest.uniprot.org/uniprotkb/P07550.fasta','spirometry':'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2009/DataFiles/SPX_F.xpt','asthma':'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2009/DataFiles/MCQ_F.xpt','protocol':'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2009/DataFiles/SPX_F.htm'})
def fetch(kv):
 k,v=kv
 if not os.path.exists(k):sp.run(['curl','-fsSL','--max-time','30',v,'-o',k],stderr=sp.DEVNULL)
 if not os.path.exists(k):return k+' failed'
 if k.endswith('.gz'):return k+' '+sp.getoutput('gzip -dc '+k+' | rg "^!Sample_(title|characteristics)|^!Series_platform_id|^!series_matrix_table_begin" | cut -c1-125 | head -10')
 if k.endswith('.pdb'):return k+' '+sp.getoutput('rg "^HETNAM|^DBREF " '+k+' | head -12')
 return (k,os.path.getsize(k),open(k,'rb').read(70))
if __name__=='__main__':
 with cf.ThreadPoolExecutor(12) as e:
  for r in e.map(fetch,urls.items()):print(r)
 import importlib.util as u
 print([k for k in ['pandas','numpy','scipy','Bio','rdkit','bs4'] if u.find_spec(k)])
