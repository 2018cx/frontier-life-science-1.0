import requests
from pathlib import Path
p=Path('/app/data/raw/geo');base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/'
files={
 'GSE146103/supp/GSE146103_Table_Normalized_counts_RN19132_NPh.txt.gz':p/'GSE146103_counts.gz',
 'GSE146102/supp/GSE146102_Table_Normalized_counts_RN19132_AEC.txt.gz':p/'GSE146102_counts.gz',
 'GSE146103/matrix/GSE146103_series_matrix.txt.gz':p/'GSE146103_matrix.gz',
 'GSE146102/matrix/GSE146102_series_matrix.txt.gz':p/'GSE146102_matrix.gz'}
for f,o in files.items():
 r=requests.get(base+f,timeout=180);print(f,r.status_code,len(r.content));o.write_bytes(r.content)
