import sys,os,time,concurrent.futures as cf
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
out='/app/data/raw/seaad';os.makedirs(out,exist_ok=True)
subs=['EC-IT','L23-IT','L4-IT','L5-ET','L5-IT','L56-NP','L6-CT','L6-IT','L6b','Pax6']
keys={
'EC-IT':'SEAAD_EC-IT_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'L23-IT':'SEAAD_L23-IT_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'L4-IT':'SEAAD_L4-IT_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'L5-ET':'SEAAD_L5-ET_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'L5-IT':'SEAAD_L5-IT_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'L56-NP':'SEAAD_L56-NP_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'L6-CT':'SEAAD_L6-CT_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'L6-IT':'SEAAD_L6-IT_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'L6b':'SEAAD_L6b_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'Pax6':'SEAAD_Pax6_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad'}
def dl(item):
 sub,key=item; dest=os.path.join(out,sub+'.h5ad')
 if os.path.exists(dest) and os.path.getsize(dest)>1000000:return sub,'exists',os.path.getsize(dest)
 u='https://sea-ad-single-cell-profiling.s3.amazonaws.com/Multiregion_2026/pseudobulk_objects/'+key
 for i in range(12):
  try:
   with requests.get(u,stream=True,timeout=180) as r:
    if r.status_code!=200: raise RuntimeError('status '+str(r.status_code))
    with open(dest+'.part','wb') as f:
     for c in r.iter_content(1024*1024):f.write(c)
   os.replace(dest+'.part',dest);return sub,'ok',os.path.getsize(dest)
  except Exception as e: time.sleep(3)
 return sub,'failed',0
with cf.ThreadPoolExecutor(max_workers=4) as ex:
 for r in ex.map(dl,keys.items()):print(r,flush=True)
