import requests,os
roots=['https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70138/suppl/']
files=['instinfo_beta.txt','instinfo_beta_instid.txt','pertinfo_beta.txt','geneinfo_beta.txt','compoundinfo_beta.txt','siginfo_beta.txt',
'GSE70138_Broad_LINCS_inst_info.txt.gz','GSE70138_Broad_LINCS_signature_info.txt.gz','GSE70138_Broad_LINCS_pert_info.txt.gz']
for fn in files:
 for root in roots:
  if fn.startswith('GSE') != root.startswith('https://ftp'):continue
  try:
   r=requests.get(root+fn,timeout=60)
   print(root+fn,r.status_code,len(r.content),flush=True)
   if r.status_code==200:
    os.makedirs('/app/data/LINCS2020',exist_ok=True);open('/app/data/LINCS2020/'+fn,'wb').write(r.content);break
  except Exception as e:print(e,flush=True)
u=roots[1];r=requests.get(u,timeout=90);print('GEO index',r.status_code,len(r.content));open('/app/data/LINCS2020_geo_index.html','w').write(r.text);print(r.text)
