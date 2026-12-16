import netpatch, requests, os, time, re, sys
BASE='https://ftp.ncbi.nlm.nih.gov/'
def size(rel):
 r=requests.get(BASE+rel,headers={'Range':'bytes=0-0'},timeout=30);r.raise_for_status()
 m=re.search(r'/(\d+)$',r.headers.get('Content-Range',''));return int(m.group(1)) if m else len(r.content)
def get(rel,out,chunk=1024*1024):
 total=size(rel); print(rel,'total',total,flush=True)
 have=os.path.getsize(out) if os.path.exists(out) else 0
 if have==total:return
 mode='ab' if have and have<total else 'wb'; have=have if mode=='ab' else 0
 with open(out,mode) as f:
  while have<total:
   end=min(total-1,have+chunk-1)
   for a in range(8):
    try:
     r=requests.get(BASE+rel,headers={'Range':f'bytes={have}-{end}'},timeout=30)
     if r.status_code not in (200,206): raise RuntimeError(r.status_code)
     if len(r.content)!=end-have+1: raise RuntimeError('short')
     f.write(r.content);have+=len(r.content);break
    except Exception as e:
     print('retry',have,e,flush=True);time.sleep(2**a)
   else:raise RuntimeError('failed')
   if have//chunk!= (have-len(r.content))//chunk: print('got',have,'/',total,flush=True)
 print('DONE',out,os.path.getsize(out),flush=True)
files={
'GSE254742':'geo/series/GSE254nnn/GSE254742/suppl/GSE254742_raw_counts.xlsx',
'GSE106241':'geo/series/GSE106nnn/GSE106241/suppl/GSE106241_Data_matrix_full.csv.gz',
'GSE110256':'geo/series/GSE110nnn/GSE110256/suppl/GSE110256_combined.count.txt.gz',
'GSE259298_bulk':'geo/series/GSE259nnn/GSE259298/suppl/GSE259298_bulkRNA_processed.rda.gz',
'GSE259298_snmeta':'geo/series/GSE259nnn/GSE259298/suppl/GSE259298_snRNA_cell_meta.csv.gz',
'GSE259298_bulkmeta':'geo/series/GSE259nnn/GSE259298/suppl/GSE259298_snRNA_sample-list.txt.gz',
'GSE327289':'geo/series/GSE327nnn/GSE327289/suppl/GSE327289_Vascular_Cells.rds',
'GSE300610_TPM':'geo/series/GSE300nnn/GSE300610/suppl/GSE300610_TPM_joined.tab.gz',
}
meta={
'GSE254742_soft':'geo/series/GSE254nnn/GSE254742/soft/GSE254742_family.soft.gz',
'GSE106241_soft':'geo/series/GSE106nnn/GSE106241/soft/GSE106241_family.soft.gz',
'GSE110256_soft':'geo/series/GSE110nnn/GSE110256/soft/GSE110256_family.soft.gz',
'GSE259298_soft':'geo/series/GSE259nnn/GSE259298/soft/GSE259298_family.soft.gz',
'GSE327289_soft':'geo/series/GSE327nnn/GSE327289/soft/GSE327289_family.soft.gz',
'GSE300610_soft':'geo/series/GSE300nnn/GSE300610/soft/GSE300610_family.soft.gz',
'GSE317746_soft':'geo/series/GSE317nnn/GSE317746/soft/GSE317746_family.soft.gz',
}
files.update(meta)
for k,rel in files.items():
 out=f'/app/data/raw/{k}__'+rel.split('/')[-1]
 try:get(rel,out)
 except Exception as e: print('ERROR',k,e,flush=True)
