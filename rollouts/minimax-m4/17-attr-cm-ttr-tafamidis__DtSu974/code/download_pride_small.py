import sys,requests,os,time
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
os.makedirs('/app/data/raw/pride',exist_ok=True)
files={
'PXD047125_samples.csv':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2026/09/PXD047125/3169_Lumos_190517_21_27_amyloid_samples.csv',
'PXD058715_metadata.xlsx':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/01/PXD058715/Sample-MetaData.xlsx',
'PXD058715_report.xlsx':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/01/PXD058715/P23001_158samp_kj6_Report_2.xls.xlsx',
'PXD027747_sdrf.tsv':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2021/12/PXD027747/PXD027747_community_annotated.sdrf.tsv',
'PXD027747_mouse.xlsx':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2021/12/PXD027747/Mouse_data_with_MS_filenames.xlsx',
'PXD027747_F021964.mztab':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2021/12/PXD027747/F021964.mztab',
'PXD071902_wt.xlsx':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/wt-ppr_final_TTR.xlsx',
'PXD071902_v30m.xlsx':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/v30m-ppr_TTR.xlsx',
'PXD071902_v122i.xlsx':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/v122i-ppr_TTR.xlsx',
'PXD071902_WT.fasta':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/WT.fasta',
'PXD071902_V30M.fasta':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/V30M.fasta',
'PXD071902_V122I.fasta':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/V122I.fasta',
'PXD071928_sdrf.tsv':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071928/PXD071928_community_annotated.sdrf.tsv',
'PXD071928_processing.zip':'http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071928/Processing_Outputs.zip',
}
s=requests.Session(); s.headers.update({'User-Agent':'Mozilla/5.0 (research data download)'})
for fn,u in files.items():
 out='/app/data/raw/pride/'+fn
 if os.path.exists(out) and os.path.getsize(out)>0: print(fn,'exists',os.path.getsize(out)); continue
 ok=False
 for attempt in range(6):
  try:
   r=s.get(u,timeout=300); print(fn,'attempt',attempt,r.status_code,len(r.content),r.headers.get('content-type'))
   if r.status_code==200 and len(r.content)>0:
    open(out,'wb').write(r.content); ok=True; break
  except Exception as e: print(fn,'attempt',attempt,'ERR',repr(e))
  time.sleep(5*(attempt+1))
 if not ok: print('FAILED',fn)
 time.sleep(2)
