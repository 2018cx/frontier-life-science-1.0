import requests, os, gzip
base='/app/analysis/data'; os.makedirs(base,exist_ok=True)
files={
 'GSE119578_count':'GSE119578_GeneCount_rpkm_by_gene_RDB.txt.gz',
 'GSE119579_count':'GSE119579_GeneCount_rpkm_by_gene_SW.txt.gz',
 'GSE94335_tpm':'GSE94335_PostQC_all_sample_TPM.txt.gz',
 'GSE94335_bud_asthma':'GSE94335_Differential_expression_BUD_vs_vehicle_asthma.txt.gz',
 'GSE94335_bud_nonasthma':'GSE94335_Differential_expression_BUD_vs_vehicle_non-asthma.txt.gz',
 'GSE58434_fpkm':'GSE58434_All_Sample_FPKM_Matrix.txt.gz',
 'GSE58434_vitd_diff':'GSE58434_asthma_control_vitD_gene_exp.diff.gz',
 'GSE52778_fpkm':'GSE52778_All_Sample_FPKM_Matrix.txt.gz',
 'GSE146374_expr':'GSE146374_RawExpData_67Indivs.csv.gz',
 'GSE63744_expr':'GSE63744_Normalized_gene_expression_data.txt.gz',
}
for name,fn in files.items():
 out=f'{base}/{name}.gz'
 if not os.path.exists(out):
  gse=name.split('_')[0]
  u='https://www.ncbi.nlm.nih.gov/geo/download/'
  for attempt in range(3):
   try:
    r=requests.get(u,params={'acc':gse,'format':'file','file':fn},timeout=90)
    r.raise_for_status()
    open(out,'wb').write(r.content)
    break
   except Exception as e: print(name,'attempt',attempt,repr(e))
 print(name, os.path.getsize(out) if os.path.exists(out) else 'FAIL')
