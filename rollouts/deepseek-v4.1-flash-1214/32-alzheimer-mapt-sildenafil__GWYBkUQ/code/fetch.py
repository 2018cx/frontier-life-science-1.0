import netpatch, requests, os, sys
base='https://ftp.ncbi.nlm.nih.gov/geo/series/'
files={
'GSE254742':'GSE254nnn/GSE254742/suppl/GSE254742_raw_counts.xlsx',
'GSE106241':'GSE106nnn/GSE106241/suppl/GSE106241_Data_matrix_full.csv.gz',
'GSE110256':'GSE110nnn/GSE110256/suppl/GSE110256_combined.count.txt.gz',
'GSE259298':'GSE259nnn/GSE259298/suppl/GSE259298_bulkRNA_processed.rda.gz',
'GSE259298_snmeta':'GSE259nnn/GSE259298/suppl/GSE259298_snRNA_cell_meta.csv.gz',
'GSE259298_bulkmeta':'GSE259nnn/GSE259298/suppl/GSE259298_snRNA_sample-list.txt.gz',
'GSE327289':'GSE327nnn/GSE327289/suppl/GSE327289_Vascular_Cells.rds',
'GSE300610_TPM':'GSE300nnn/GSE300610/suppl/GSE300610_TPM_joined.tab.gz',
'GSE300610_FPKM':'GSE300nnn/GSE300610/suppl/GSE300610_FPKM_joined.tab.gz',
}
for k,rel in files.items():
 out=f'/app/data/raw/geo/{k}__'+rel.split('/')[-1]
 if os.path.exists(out) and os.path.getsize(out)>1000: continue
 r=requests.get(base+rel,timeout=120,stream=True); r.raise_for_status()
 with open(out,'wb') as f:
  for ch in r.iter_content(1024*1024): f.write(ch)
 print(k,os.path.getsize(out),out)
