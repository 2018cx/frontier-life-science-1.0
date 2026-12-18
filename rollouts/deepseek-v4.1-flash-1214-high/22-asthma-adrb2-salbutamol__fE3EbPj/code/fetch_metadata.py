import requests, os, json, time
os.makedirs('/app/analysis/data',exist_ok=True)
gs=['GSE119578','GSE119579','GSE58434','GSE52778','GSE94335','GSE63744','GSE220972','GSE146374','GSE63383','GSE38003']
for g in gs:
    p=f'/app/analysis/data/{g}_series_matrix.txt.gz'
    if not os.path.exists(p):
        try:
            r=requests.get('https://ftp.ncbi.nlm.nih.gov/geo/series/'+g[:-3]+'nnn/'+g+'/matrix/'+g+'_series_matrix.txt.gz',timeout=60)
            print(g,r.status_code,len(r.content))
            if r.status_code==200: open(p,'wb').write(r.content)
        except Exception as e: print(g,'ERR',repr(e))
