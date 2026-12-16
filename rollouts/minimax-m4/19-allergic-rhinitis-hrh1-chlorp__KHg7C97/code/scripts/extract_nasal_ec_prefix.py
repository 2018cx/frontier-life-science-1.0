#!/usr/bin/env python3
"""Download a byte-range prefix of each GEO gzip matrix, decompress the available stream,
and retain complete rows for a predeclared marker panel. This is explicitly a prefix extraction."""
import os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
RAW='/app/analysis/raw/nasal_ec_prefix'; os.makedirs(RAW,exist_ok=True)
NBYTES=100*1024*1024
base='https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/'
files={
 'human_male_1':('GSM6276892','GSM6276892_male_1_normalized_expression_matrix.csv.gz','human'),
 'human_male_2':('GSM6276893','GSM6276893_male_2_normalized_expression_matrix.csv.gz','human'),
 'human_female_1':('GSM6276894','GSM6276894_female_1_normalized_expression_matrix.csv.gz','human'),
 'human_female_2':('GSM6276895','GSM6276895_female_2_normalized_expression_matrix.csv.gz','human'),
}
human=['HRH1','PECAM1','VWF','EMCN','KDR','CDH5','RAMP2','PLVAP','ESAM','ENG','ACTB','GAPDH','PTPRC','COL1A1','DCN','SNAP25','SLC1A3','HPGDS','HDC','TPSAB1','TPSB2','CPA3','KIT']
def run(item):
 name,(gsm,fn,species)=item
 pat='^"('+'|'.join(human)+')",'
 url=base+gsm+'/suppl/'+fn
 part=f'{RAW}/{name}.prefix.gz'; out=f'{RAW}/{name}_selected.csv'
 curl=['curl','-sSL','--fail','--retry','5','--retry-delay','2','--max-time','1800','--doh-url','https://1.1.1.1/dns-query','-r',f'0-{NBYTES-1}','-o',part,url]
 p=subprocess.run(curl,capture_output=True,text=True)
 if p.returncode: return name,'curl_error',p.returncode,p.stderr[-500:],os.path.getsize(part) if os.path.exists(part) else -1
 cmd=f'''gzip -dc "{part}" 2>/dev/null | awk 'NR==1 || /{pat}/' > "{out}"'''
 q=subprocess.run(['sh','-c',cmd],capture_output=True,text=True)
 return name,'ok',q.returncode,q.stderr[-500:],os.path.getsize(out)
only=sys.argv[1:] or list(files)
with ThreadPoolExecutor(max_workers=2) as ex:
 for r in ex.map(run,[(k,files[k]) for k in only]): print(r,flush=True)
