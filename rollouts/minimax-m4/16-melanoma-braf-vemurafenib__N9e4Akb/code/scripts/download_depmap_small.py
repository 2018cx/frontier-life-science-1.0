import sys,os,hashlib,time
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
files={
'README.txt':'https://ndownloader.figshare.com/files/51065795',
'Model.csv':'https://ndownloader.figshare.com/files/51065297',
'OmicsSomaticMutationsMatrixHotspot.csv':'https://ndownloader.figshare.com/files/51065750',
'AvanaGuideMap.csv':'https://ndownloader.figshare.com/files/51063575',
'CRISPRScreenMap.csv':'https://ndownloader.figshare.com/files/51065159',
'CRISPRInitialOffset.csv':'https://ndownloader.figshare.com/files/51065120',
'AchillesCommonEssentialControls.csv':'https://ndownloader.figshare.com/files/51063560',
'AchillesNonessentialControls.csv':'https://ndownloader.figshare.com/files/51063566',
'AchillesHighVarianceGeneControls.csv':'https://ndownloader.figshare.com/files/51063563',
'AchillesScreenQCReport.csv':'https://ndownloader.figshare.com/files/51063569',
'CRISPRInferredCommonEssentials.csv':'https://ndownloader.figshare.com/files/51064916',
'CRISPRInferredGuideEfficacy.csv':'https://ndownloader.figshare.com/files/51064919',
}
out='/app/analysis/data/depmap24q4';os.makedirs(out,exist_ok=True)
s=requests.Session()
for name,u in files.items():
 d=os.path.join(out,name)
 if not os.path.exists(d):
  for a in range(5):
   try:
    r=s.get(u,timeout=300);r.raise_for_status();open(d,'wb').write(r.content);break
   except Exception as e:
    print('retry',name,a,e,flush=True);time.sleep(3)
 print(name,os.path.getsize(d),hashlib.sha256(open(d,'rb').read()).hexdigest(),flush=True)
