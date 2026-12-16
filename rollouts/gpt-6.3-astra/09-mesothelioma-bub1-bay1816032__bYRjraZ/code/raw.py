from fetch import *
import json,hashlib
def grab(f):
 k=f['name'];u=f['download_url'];print(k,u,flush=True)
 try:
  with requests.get(u,stream=True,timeout=150) as r:
   print(k,r.status_code,flush=True);r.raise_for_status();h=hashlib.md5()
   with open(k+'.tmp','wb') as out:
    for b in r.iter_content(1024**2):out.write(b);h.update(b)
   assert h.hexdigest()==f['computed_md5'];os.replace(k+'.tmp',k);print(k,'verified',flush=True)
 except Exception as e: print(k,type(e),flush=True)
fs=json.load(open('fig'))['files'];list(cf.ThreadPoolExecutor(10).map(grab,[f for f in fs if f['name'].split('.')[0] in 'OmicsDefaultModelProfiles OmicsSignaturesProfile AvanaRawReadcounts AvanaGuideMap OmicsAbsoluteCNSegmentsProfile CRISPRGeneEffect AchillesNonessentialControls AchillesCommonEssentialControls'.split() and (not os.path.exists(f['name']) or not os.stat(f['name']).st_size)]))
