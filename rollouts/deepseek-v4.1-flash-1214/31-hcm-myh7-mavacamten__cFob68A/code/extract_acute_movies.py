import sys, os
sys.path.insert(0,'/app/analysis')
from remote_zip import RemoteZip
url='https://zenodo.org/api/records/15389034/files/data_acute_drug_treatment.zip/content'
want={
 'mava':'data_acute_drug_treatment/mavacamten_0p1uM/2022_10_13_20kPa_Diff389_Day28_01uM_Mavacamten_Well4_lif_Series044.tif',
 'control':'data_acute_drug_treatment/control/2022_10_13_20kPa_Diff389_Day28_Control_Well3_lif_Series010.tif',
 'mava2':'data_acute_drug_treatment/mavacamten_0p1uM/2022_10_13_20kPa_Diff389_Day28_01uM_Mavacamten_Well4_lif_Series004.tif',
 'mava3':'data_acute_drug_treatment/mavacamten_0p1uM/2022_10_22_20kPa_Diff427_Day23_01uM_Mavacamten_Well4_lif_Series034.tif',
 'control2':'data_acute_drug_treatment/control/2022_10_13_20kPa_Diff389_Day28_Control_Well5_lif_Series030.tif',
 'control3':'data_acute_drug_treatment/control/2022_10_22_20kPa_Diff427_Day23_Control_Well1a_lif_Series016.tif',
}
if not all(os.path.exists('/app/data/raw/acute_'+k+'.tif') for k in want):
 z=RemoteZip(url)
 print('loaded central directory',len(z.entries))
 for k,name in want.items():
  p='/app/data/raw/acute_'+k+'.tif'
  if os.path.exists(p):continue
  b=z.read_parallel(name,workers=128);open(p,'wb').write(b);print(k,len(b),p)
