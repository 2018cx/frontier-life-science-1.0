from pathlib import Path
import zipfile
for p in Path('/app/data/raw').glob('*.zip'):
 try:
  z=zipfile.ZipFile(p)
  print(p.name,'size',p.stat().st_size,'members',z.namelist(),'bad',z.testzip())
 except Exception as e:print(p.name,p.stat().st_size,type(e).__name__)
for p in Path('/app/data/raw').glob('*.complete'):print(p.name,p.stat().st_size)
