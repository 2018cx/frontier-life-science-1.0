import sys,os,time,concurrent.futures as cf
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
out='/app/data/raw/seaad_glia';os.makedirs(out,exist_ok=True)
keys={
'Astrocyte':'SEAAD_Astrocyte_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'Immune':'SEAAD_Immune_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'Oligodendrocyte':'SEAAD_Oligodendrocyte_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'OPC':'SEAAD_OPC_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'Endothelial':'SEAAD_Endothelial_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad',
'VLMC':'SEAAD_VLMC-Perivascular_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad'}
def dl(item):
 sub,key=item;dest=os.path.join(out,sub+'.h5ad')
 if os.path.exists(dest) and os.path.getsize(dest)>1000000:return sub,'exists',os.path.getsize(dest)
 u='https://sea-ad-single-cell-profiling.s3.amazonaws.com/Multiregion_2026/pseudobulk_objects/'+key
 for i in range(12):
  try:
   with requests.get(u,stream=True,timeout=180) as r:
    if r.status_code!=200:raise RuntimeError(r.status_code)
    with open(dest+'.part','wb') as f:
     for c in r.iter_content(1024*1024):f.write(c)
   os.replace(dest+'.part',dest);return sub,'ok',os.path.getsize(dest)
  except Exception as e:time.sleep(3)
 return sub,'failed',0
with cf.ThreadPoolExecutor(max_workers=3) as ex:
 for r in ex.map(dl,keys.items()):print(r,flush=True)
