"""Replay analyses from the retained measured inputs. Run from any directory."""
import os,sys,subprocess,hashlib
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
for row in Path('checksums.tsv').read_text().splitlines():
 name,sha=row.split('\t'); assert hashlib.file_digest(open(name,'rb'),'sha256').hexdigest()==sha,name
jobs={'tumor':['tumor.py'],'structure':['structure.py'],'trials':['-c','import clinical;clinical.trial()'],'mono':['-c','import clinical;clinical.mono()'],'runin':['-c','import clinical;clinical.runin()'],'dependency':['dependency.py'],'robust':['robust.py'],'joint':['joint.py'],'figure':['figure.py']}
for name,cmd in jobs.items():
 print(name,flush=True)
 with open('out/'+name+'.log','w') as log:subprocess.run([sys.executable,*cmd],stdout=log,check=True)
