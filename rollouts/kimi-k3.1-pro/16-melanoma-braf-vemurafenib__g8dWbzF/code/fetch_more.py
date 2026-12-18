from pathlib import Path
import requests
ROOT=Path('/app/data')
FILES={
'https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.4/GDSC2_public_raw_data_24Jul22.csv':'GDSC2_public_raw_data_24Jul22.csv',
'https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.4/GDSC2_fitted_dose_response_24Jul22.csv':'GDSC2_fitted_dose_response_24Jul22.csv',
'https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.4/Cell_Lines_Details.xlsx':'GDSC_Cell_Lines_Details.xlsx',
'https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.4/screened_compounds_rel_8.4.csv':'GDSC_screened_compounds_rel_8.4.csv',
'https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.4/GDSC_Raw_Data_Description.pdf':'GDSC_Raw_Data_Description.pdf',
'https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.4/GDSC_Fitted_Data_Description.pdf':'GDSC_Fitted_Data_Description.pdf',
'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE188nnn/GSE188469/suppl/GSE188469_RAW.tar':'GSE188469_RAW.tar',
}
for url,name in FILES.items():
 p=ROOT/name
 if p.exists() and p.name!='GDSC2_public_raw_data_24Jul22.csv' and p.stat().st_size>0:
  print('retained',name,p.stat().st_size,flush=True);continue
 with requests.get(url,stream=True,timeout=(30,600)) as r:
  r.raise_for_status()
  with p.open('wb') as f:
   for chunk in r.iter_content(4*1024*1024):f.write(chunk)
 print('downloaded',name,p.stat().st_size,flush=True)
