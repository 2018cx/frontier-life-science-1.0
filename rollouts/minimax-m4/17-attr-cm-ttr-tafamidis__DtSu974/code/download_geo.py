import sys,requests,os
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
os.makedirs('/app/data/raw/geo',exist_ok=True)
files={
'GSE294021_Raw_counts.tsv.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294021/suppl/GSE294021_Raw_counts.tsv.gz',
'GSE153541_cell_metadata.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153541/suppl/GSE153541_cell_metadata.txt.gz',
'GSE153541_raw_star_counts_trimmed.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153541/suppl/GSE153541_raw_star_counts_trimmed.txt.gz',
'GSE175917_raw_counts.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE175nnn/GSE175917/suppl/GSE175917_raw_counts.txt.gz',
}
for fn,u in files.items():
 r=requests.get(u,timeout=180); print(fn,r.status_code,len(r.content)); open('/app/data/raw/geo/'+fn,'wb').write(r.content)
