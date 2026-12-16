import dns_patch,requests
for sub in ['CSV','Concise','JSON','XML','ASN','Extras']:
 u=f'https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/{sub}/'
 r=requests.get(u,timeout=60); print('\n',u,r.status_code,len(r.content)); print(r.text[:3000])
