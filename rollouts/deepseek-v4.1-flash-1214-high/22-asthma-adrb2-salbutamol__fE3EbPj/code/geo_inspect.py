import requests, re
GSES=['GSE220972','GSE146374','GSE146376','GSE146377','GSE94335','GSE119580','GSE119579','GSE119578','GSE63383','GSE38003','GSE58434','GSE35643','GSE52778','GSE63744','GSE193816','GSE269354']
for g in GSES:
    try:
        u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/suppl/'
        r=requests.get(u,timeout=30)
        files=re.findall(r'href="([^"/]+)"',r.text)
        files=[f for f in files if f not in ('../',)]
        print(g, r.status_code, len(files), files[:12])
    except Exception as e: print(g,'ERR',repr(e))
