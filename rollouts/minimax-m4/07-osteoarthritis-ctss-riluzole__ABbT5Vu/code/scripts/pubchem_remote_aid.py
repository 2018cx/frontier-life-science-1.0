import dns_patch, requests, zipfile, os, sys, json
sys.path.insert(0,'/app/analysis/scripts')
from remote_zip import HTTPRangeFile
url='https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Data/0000001_0001000.zip'
f=HTTPRangeFile(url); print('size',f.size,'ranges',f.accept_ranges)
z=zipfile.ZipFile(f)
names=[n for n in z.namelist() if '501' in os.path.basename(n).lower()]
print('members',len(z.namelist()),'matches',names)
for n in names:
    data=z.read(n); out='/app/analysis/data/pubchem_AID501/'+os.path.basename(n); open(out,'wb').write(data); print(n,len(data),out)
    print(data[:1000].decode('utf-8','replace'))
