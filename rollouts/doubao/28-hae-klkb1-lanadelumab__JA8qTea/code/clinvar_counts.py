import requests, time, json
s=requests.Session()
BASE="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
contact=["SERPING1","F12","PLG","KNG1","ANGPT1","MYOF","HS3ST6","KLKB1"]
controls=["F2","F9","F10","F11","F5","F7","SERPINC1","PROC","PROS1","FGA","FGB","FGG"]
def esearch(term):
    for i in range(5):
        try:
            r=s.get(BASE+"/esearch.fcgi",params={"db":"clinvar","term":term,"retmode":"json","retmax":0},timeout=45)
            return int(r.json()["esearchresult"]["count"])
        except Exception as e:
            time.sleep(2*(i+1))
    raise RuntimeError(term)
out={}
for g in contact+controls:
    total=esearch(f'{g}[gene]')
    hae=esearch(f'{g}[gene] AND angioedema[all]')
    out[g]={"clinvar_total":total,"angioedema_hits":hae}
    print(g,total,hae); time.sleep(0.4)
json.dump(out,open("clinvar_counts.json","w"),indent=1)
