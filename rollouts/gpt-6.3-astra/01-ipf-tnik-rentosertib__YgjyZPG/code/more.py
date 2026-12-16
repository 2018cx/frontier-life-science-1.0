from fetch import *
d={}
for i in [570,17586,15207,96,6244,1739,14550]:
 for sub,ext in [('annot','annot.gz'),('soft','family.soft.gz')]:d[f'{i}.{sub}.gz']=f'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL{str(i)[:-3]}nnn/GPL{i}/{sub}/GPL{i}.{ext}'
for i in [32537,53845,110147,47460,150910,124685,134692,47460,136831,135893]:
 for sub in ['matrix','suppl']:
  d[f'{i}.{sub}']=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{str(i)[:-3]}nnn/GSE{i}/{sub}/'
for j in [14550,6480]: d[f'47460.{j}.gz']=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE47nnn/GSE47460/matrix/GSE47460-GPL{j}_series_matrix.txt.gz'
batch(d)
