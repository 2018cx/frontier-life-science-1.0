from fetch import fetch
from concurrent.futures import ThreadPoolExecutor
b='https://sea-ad-single-cell-profiling.s3.amazonaws.com/Multiregion_2026/'
classes=['Astrocyte','Immune','L4-IT','CA2-4','Oligodendrocyte']
p=[(c+'.h5ad',b+'pseudobulk_objects/SEAAD_'+c+'_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad') for c in classes]
p+=[('cps.csv',b+'model_outputs/continuous_pseudo-progression_score/Global_and_Local_CPS.20260105.csv')]
with ThreadPoolExecutor() as e:list(e.map(fetch,p))
