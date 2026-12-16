import subprocess as sp, pathlib, concurrent.futures as cf
root=pathlib.Path('/app/data/raw'); work=root/'target_samples';work.mkdir(exist_ok=True)
# Independently downloaded filtered 10x matrices; each file is available from its GEO sample record.
base='https://ftp.ncbi.nlm.nih.gov/geo/samples/'
lines=(root/'GSE169454_filelist.txt').read_text().splitlines(); fs=[a.split('\t')[1] for a in lines if '_filtered_' in a];print(fs,flush=True)
def get(f):
 g=f.split('_')[0]; a=f'{base}{g[:-3]}nnn/{g}/suppl/{f}'; p=work/f
 if p.exists():return
 for i in range(2):
  z=sp.run(['curl','-fsSL','--max-time','28','-o',str(p)+'.tmp',a+('' if i==0 else '?v=1')],capture_output=True)
  if z.returncode==0:
   pathlib.Path(str(p)+'.tmp').rename(p);print(f,p.stat().st_size,flush=True);return
 print('fail',f,z.stderr.decode().strip(),flush=True)
with cf.ThreadPoolExecutor(20) as ex:list(ex.map(get,fs))
