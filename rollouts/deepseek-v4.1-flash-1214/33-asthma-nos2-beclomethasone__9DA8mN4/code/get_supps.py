import sys;sys.path.insert(0,'/app/analysis');import net
import requests,os
items={
'GSE67472_mat':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67472/matrix/GSE67472_series_matrix.txt.gz',
'GSE43696_mat':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43696/matrix/GSE43696_series_matrix.txt.gz',
'GSE63142_mat':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63142/matrix/GSE63142_series_matrix.txt.gz',
'GSE76262_mat':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE76nnn/GSE76262/matrix/GSE76262_series_matrix.txt.gz',
'GSE161245_counts':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161245/suppl/GSE161245_RAW.tar',
'GSE242048_raw':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE242nnn/GSE242048/suppl/GSE242048_Raw_counts_B_BR_Pl.txt.gz',
'GSE242048_meta':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE242nnn/GSE242048/matrix/GSE242048_series_matrix.txt.gz',
'GSE162120_counts':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162120/suppl/GSE162120_gene_NumReads.txt.gz',
'GSE162120_meta':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162120/matrix/GSE162120_series_matrix.txt.gz',
'GSE23611_mat':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE23nnn/GSE23611/matrix/GSE23611_series_matrix.txt.gz',
'GSE36221_mat':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36221/matrix/GSE36221_series_matrix.txt.gz',
}
os.makedirs('/app/analysis/data',exist_ok=True)
for n,u in items.items():
 p=f'/app/analysis/data/{n}.gz' if u.endswith('.gz') else f'/app/analysis/data/{n}.tar'
 if not os.path.exists(p) or os.path.getsize(p)<1000:
  r=requests.get(u,timeout=120); print(n,r.status_code,len(r.content),u,flush=True)
  open(p,'wb').write(r.content)
 else: print(n,'exists',os.path.getsize(p))
