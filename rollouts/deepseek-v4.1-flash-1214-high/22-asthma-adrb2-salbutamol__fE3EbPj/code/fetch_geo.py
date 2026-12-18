import requests, os, gzip, shutil
base='/app/analysis/data'; os.makedirs(base,exist_ok=True)
files={
 'GSE119578_count':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE119nnn/GSE119578/suppl/GSE119578_GeneCount_rpkm_by_gene_RDB.txt.gz',
 'GSE119579_count':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE119nnn/GSE119579/suppl/GSE119579_GeneCount_rpkm_by_gene_SW.txt.gz',
 'GSE94335_tpm':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE94nnn/GSE94335/suppl/GSE94335_PostQC_all_sample_TPM.txt.gz',
 'GSE94335_bud_asthma':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE94nnn/GSE94335/suppl/GSE94335_Differential_expression_BUD_vs_vehicle_asthma.txt.gz',
 'GSE94335_bud_nonasthma':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE94nnn/GSE94335/suppl/GSE94335_Differential_expression_BUD_vs_vehicle_non-asthma.txt.gz',
 'GSE58434_fpkm':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58434/suppl/GSE58434_All_Sample_FPKM_Matrix.txt.gz',
 'GSE58434_vitd_diff':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58434/suppl/GSE58434_asthma_control_vitD_gene_exp.diff.gz',
 'GSE52778_fpkm':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/GSE52778/suppl/GSE52778_All_Sample_FPKM_Matrix.txt.gz',
 'GSE146374_expr':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/GSE146374/suppl/GSE146374_RawExpData_67Indivs.csv.gz',
 'GSE63744_expr':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63744/suppl/GSE63744_Normalized_gene_expression_data.txt.gz',
}
for name,url in files.items():
    out=f'{base}/{name}.gz'
    if not os.path.exists(out):
        r=requests.get(url,timeout=120); r.raise_for_status(); open(out,'wb').write(r.content)
    print(name, os.path.getsize(out))
for gse in ['GSE119578','GSE119579','GSE94335','GSE58434','GSE52778','GSE146374','GSE63744','GSE63383']:
    out=f'{base}/{gse}_metadata.txt'
    if not os.path.exists(out):
        r=requests.get(f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=brief',timeout=60); r.raise_for_status(); open(out,'w').write(r.text)
    print(gse,'metadata',os.path.getsize(out))
