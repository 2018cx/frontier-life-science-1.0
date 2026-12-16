import net,requests,os
files=[
('GSE58434','matrix','GSE58434_series_matrix.txt.gz'),
('GSE58434','suppl','GSE58434_All_Sample_FPKM_Matrix.txt.gz'),
('GSE52778','matrix','GSE52778_series_matrix.txt.gz'),
('GSE52778','suppl','GSE52778_All_Sample_FPKM_Matrix.txt.gz'),
('GSE38003','matrix','GSE38003_series_matrix.txt.gz'),
('GSE63744','matrix','GSE63744_series_matrix.txt.gz'),
('GSE63744','suppl','GSE63744_Normalized_gene_expression_data.txt.gz')]
os.makedirs('/app/data/geo',exist_ok=True)
for gse,kind,name in files:
 prefix=gse[:-3]+'nnn'; u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/{kind}/{name}'
 p=f'/app/data/geo/{name}'
 if not os.path.exists(p):
  r=requests.get(u,timeout=120); r.raise_for_status(); open(p,'wb').write(r.content)
 print(name,os.path.getsize(p))
