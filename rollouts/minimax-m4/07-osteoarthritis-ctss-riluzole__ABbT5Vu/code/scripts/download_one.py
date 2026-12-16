import dns_patch,requests,os
urls=['https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2807nnn/GSM2807808/suppl/GSM2807808_P9_TPM.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2807nnn/GSM2807841/suppl/GSM2807841_P42_TPM.txt.gz']
for u in urls:
 r=requests.get(u,timeout=120); print(u,r.status_code,len(r.content)); p='/app/analysis/data/'+u.rsplit('/',1)[1]; open(p,'wb').write(r.content)
