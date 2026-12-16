import dns_patch,requests
for u in ['https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Data/','https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Data/0000001_0001000/','https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Description/','https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Description/0000001_0001000/']:
 r=requests.get(u,timeout=60); print('\n',u,r.status_code,len(r.content)); print(r.text[:3000])
