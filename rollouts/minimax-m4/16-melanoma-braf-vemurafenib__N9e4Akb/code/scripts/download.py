import sys, os, hashlib, time
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil, requests
outdir='/app/analysis/data'
items = [
('GSE188469_RAW.tar','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE188nnn/GSE188469/suppl/GSE188469_RAW.tar'),
('GSE75299_PatientFPKM.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE75nnn/GSE75299/suppl/GSE75299_PatientFPKM.txt.gz'),
('GSE161430_Processed_table_TPM.csv.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161430/suppl/GSE161430_Processed_table_TPM.csv.gz'),
('GSE50535_diffexp_3.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50535/suppl/GSE50535_diffexp_3.txt.gz'),
]
s=requests.Session()
for name,url in items:
    dest=os.path.join(outdir,name)
    if not os.path.exists(dest):
        for attempt in range(5):
            try:
                with s.get(url,stream=True,timeout=120) as r:
                    r.raise_for_status()
                    with open(dest+'.part','wb') as f:
                        for chunk in r.iter_content(1<<20): f.write(chunk)
                os.replace(dest+'.part',dest); break
            except Exception as e:
                print('retry',name,attempt,e); time.sleep(3)
    h=hashlib.sha256(open(dest,'rb').read()).hexdigest()
    print(name,os.path.getsize(dest),h)
