from common import *
# Access only original numeric figures and tables. No OCR or text extraction.
def jp(ident):
 j='jjp' if ident.startswith('jjp') else 'fpj1944'; tag=ident.removeprefix('jjp');v,i,p=tag.split('_');url=f'https://www.jstage.jst.go.jp/article/{j}/{v}/{i}/{tag}/_pdf'; name=ident+'.pdf';path=raw/name
 if path.exists():return (name,path.stat().st_size)
 for retry in range(5):
  b=bytearray()
  try:
   with requests.get(url,stream=True,timeout=75) as r:
    if r.status_code==404:return name,'404'
    r.raise_for_status()
    for c in r.iter_content(65536):b.extend(c)
  except Exception as e: print(name,len(b),str(e)[:120],flush=True)
  if b'%%EOF' in b[-200:]:
   path.write_bytes(b)
   with open(base/'sources.tsv','a') as out:print(name,len(b),hashlib.sha256(b).hexdigest(),url,sep='\t',file=out)
   return (name,len(b))
  if len(b)>0 and (not (raw/(name+'.part')).exists() or (raw/(name+'.part')).stat().st_size<len(b)): (raw/(name+'.part')).write_bytes(b)
if __name__=='__main__':pool(jp,sys.argv[1:],4)
