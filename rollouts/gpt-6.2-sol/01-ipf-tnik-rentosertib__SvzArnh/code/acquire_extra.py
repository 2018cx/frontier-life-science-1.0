import requests,concurrent.futures,re,pathlib,time
D=pathlib.Path('data')
gs='GSE158542 GSE130348 GSE178518 GSE272972 GSE185492 GSE130983 GSE95766 GSE135893 GSE124685 GSE101286 GSE71351 GSE161364'.split()
def get(u,tries=3,stream=False):
 for n in range(tries):
  try:
   r=requests.get(u,timeout=(7,35),stream=stream)
   if r.ok:return r
  except Exception:pass
 return None
def geo(g):
 base='https://ftp.ncbi.nlm.nih.gov/geo/series/'+g[:-3]+'nnn/'+g
 r=get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+g+'&targ=self&form=text&view=quick')
 if r:
  lines=[l for l in r.text.splitlines() if l.startswith(('!Series_title','!Series_overall_design','!Series_supplementary_file','!Series_platform_id'))]; print(g,lines,flush=True)
  (D/(g+'.geo')).write_text('\n'.join(lines))
  for line in lines:
   if not line.startswith('!Series_supplementary_file') or 'ftp://' not in line:continue
   u=line.split(' = ')[1].replace('ftp://','https://'); tail=u.split('/')[-1];
   if g in ['GSE158542','GSE130348','GSE178518','GSE185492','GSE272972','GSE161364'] and not tail.endswith(('.tar','.zip','.loom','.rds','.h5ad')):
    save(u,tail)
 if g in ['GSE158542','GSE130348','GSE178518','GSE185492','GSE272972','GSE161364']:
  save(base+'/matrix/'+g+'_series_matrix.txt.gz',g+'.matrix.gz')
def save(u,tail):
 r=get(u,3,True)
 if r:
  try:
   with (D/(tail+'.part')).open('wb') as w:
    for ch in r.iter_content(1024*1024):w.write(ch)
   (D/(tail+'.part')).rename(D/tail);print('saved',tail,(D/tail).stat().st_size,flush=True)
  except Exception as e: print(tail,e,flush=True)
 else:print('failed',tail,flush=True)
list(concurrent.futures.ThreadPoolExecutor(16).map(geo,gs))
