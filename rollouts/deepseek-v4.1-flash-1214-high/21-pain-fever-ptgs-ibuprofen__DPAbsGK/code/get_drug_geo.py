import requests,os
for g in ['GSE108369','GSE67306','GSE120596']:
 u='https://ftp.ncbi.nlm.nih.gov/geo/series/'+g[:-3]+'nnn/'+g+'/matrix/'+g+'_series_matrix.txt.gz'
 r=requests.get(u,timeout=180)
 print(g,r.status_code,len(r.content))
 open(f'/app/analysis/{g}_series_matrix.txt.gz','wb').write(r.content)
