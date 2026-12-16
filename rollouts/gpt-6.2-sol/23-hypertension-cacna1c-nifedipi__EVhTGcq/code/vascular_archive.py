from remotezip import RemoteZip
from pathlib import Path
import sys
url='https://zenodo.org/records/18499605/files/Voorhees%20et%20al.zip'
with RemoteZip(url, initial_buffer_size=400000, timeout=30) as z:
 if len(sys.argv)==1:
  for i in z.infolist(): print(i.file_size,i.filename)
 else:
  for i in z.infolist():
   if not i.is_dir() and not i.filename.startswith("__MACOSX") and any(word.casefold() in i.filename.casefold() for word in sys.argv[1:]):
    p=Path('data/raw/vascular', i.filename)
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_bytes(z.read(i)); print(p, i.file_size,flush=True)
