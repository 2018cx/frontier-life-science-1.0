import concurrent.futures as cf,sys,requests,os,time
base='https://sea-ad-single-cell-profiling.s3.amazonaws.com/Multiregion_2026/pseudobulk_objects/'
sets={'Immune':123541128,'Astrocyte':169149269,'Sub-CA1':10394257,'CA2-4':9114620,'Endothelial':38162946,'Oligodendrocyte':147165901}
chunk=524288

def block(name,i):
 path,url,n,fd=files[name]; end=min(i+chunk,n)-1
 for a in range(4):
  try:
   r=requests.get(url,headers={'Range':f'bytes={i}-{end}'},timeout=25)
   assert r.status_code==206 and len(r.content)==end-i+1 and r.headers['Content-Range']==f'bytes {i}-{end}/{n}', (r.status_code,r.headers.get('Content-Range'))
   os.pwrite(fd,r.content,i); return name
  except Exception as e:
   if a==3: raise

groups=sys.argv[1:] or list(sets)
files={}
for name in groups:
 path=f'data/{name}.fast'
 url=base+f'SEAAD_{name}_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad'; n=sets[name]
 fd=os.open(path,os.O_WRONLY|os.O_CREAT|os.O_TRUNC); os.ftruncate(fd,n); files[name]=(path,url,n,fd)
with cf.ThreadPoolExecutor(max_workers=24) as p:
 jobs={p.submit(block,name,i) for name in groups for i in range(0,sets[name],chunk)}
 left={name:(sets[name]+chunk-1)//chunk for name in groups}
 for j in cf.as_completed(jobs):
  name=j.result(); left[name]-=1
  if left[name]%50==0: print(name,'blocks remaining',left[name],flush=True)
  if not left[name]:
   path,url,n,fd=files[name]; os.close(fd); os.rename(path,f'data/{name}.h5ad'); print('done',name,flush=True)
