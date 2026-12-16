#!/usr/bin/env python3
"""Stream GEO normalized nasal endothelial matrices and retain only a predeclared marker panel.
No full matrix is written. Each output is the original header plus selected gene rows."""
import os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
RAW='/app/analysis/raw/nasal_ec'; os.makedirs(RAW,exist_ok=True)
base='https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/'
files={
 'human_male_1':('GSM6276892','GSM6276892_male_1_normalized_expression_matrix.csv.gz','human'),
 'human_male_2':('GSM6276893','GSM6276893_male_2_normalized_expression_matrix.csv.gz','human'),
 'human_female_1':('GSM6276894','GSM6276894_female_1_normalized_expression_matrix.csv.gz','human'),
 'human_female_2':('GSM6276895','GSM6276895_female_2_normalized_expression_matrix.csv.gz','human'),
 'mouse_ec_control':('GSM6276896','GSM6276896_10X_ec_ct_normalized_expression_matrix.csv.gz','mouse'),
 'mouse_ec_allergic_rhinitis':('GSM6276897','GSM6276897_10X_ec_ar_normalized_expression_matrix.csv.gz','mouse'),
}
human=['HRH1','PECAM1','VWF','EMCN','KDR','CDH5','RAMP2','PLVAP','ESAM','ENG','ACTB','GAPDH','PTPRC','COL1A1','DCN','SNAP25','SLC1A3','HPGDS','HDC','TPSAB1','TPSB2','CPA3','KIT']
mouse=['Hrh1','Pecam1','Vwf','Emcn','Kdr','Cdh5','Ramp2','Plvap','Esam','Eng','Actb','Gapdh','Ptprc','Col1a1','Dcn','Snap25','Slc1a3','Hpgds','Hdc','Tpsab1','Tpsb2','Cpa3','Kit']
def run(item):
 name,(gsm,fn,species)=item
 genes=human if species=='human' else mouse
 pat='^"('+'|'.join(genes)+')",'
 url=base+gsm+'/suppl/'+fn
 out=f'{RAW}/{name}_selected.csv'
 cmd=f'''curl -sSL --retry 3 --max-time 3600 --doh-url https://1.1.1.1/dns-query "{url}" | gzip -dc | awk 'NR==1 || /{pat}/' > "{out}"'''
 p=subprocess.run(['sh','-c',cmd],capture_output=True,text=True)
 return name,p.returncode,p.stderr,os.path.getsize(out) if os.path.exists(out) else -1
only=sys.argv[1:] or list(files)
with ThreadPoolExecutor(max_workers=3) as ex:
 for r in ex.map(run,[(k,files[k]) for k in only]): print(r,flush=True)
