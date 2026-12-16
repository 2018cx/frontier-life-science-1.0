from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
from pathlib import Path
import pandas as pd
p=PDBParser(QUIET=True);P=Path('/app/data/raw/pdb')
AA=set('ACDEFGHIKLMNPQRSTVWY')
def seq(pid,ch):
 s=p.get_structure(pid,P/f'{pid}.pdb');return ''.join(seq1(r.resname) for r in s[0][ch] if r.id[0]==' ' and r.resname in {'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'})
def ident(a,b):
 al=PairwiseAligner();al.mode='global';al.match_score=1;al.mismatch_score=0;al.open_gap_score=-1;al.extend_gap_score=-1
 x=al.align(a,b)[0];matches=sum(a[i]==b[j] for (i0,i1),(j0,j1) in zip(x.aligned[0],x.aligned[1]) for i,j in zip(range(i0,i1),range(j0,j1)))
 return matches,len(a),len(b),matches/max(len(a),len(b))
rows=[]
refH=seq('6WGL','A');refL=seq('6WGL','B')
for pid in ['6WG8','6WGB','6WGJ','6WGK']:
 if not (P/f'{pid}.pdb').exists():
  import requests,sys
  sys.path.insert(0,'/app/analysis');from net_dns import install;install()
  r=requests.get(f'https://files.rcsb.org/download/{pid}.pdb',timeout=120);(P/f'{pid}.pdb').write_bytes(r.content)
 h=seq(pid,'A');l=seq(pid,'B')
 rows.append({'pdb_id':pid,'heavy_length':len(h),'light_length':len(l),'heavy_identity_to_6WGL':ident(refH,h)[3],'light_identity_to_6WGL':ident(refL,l)[3],
              'heavy_exact':refH==h,'light_exact':refL==l})
pd.DataFrame(rows).to_csv('/app/analysis/tables/dupilumab_sequence_controls.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
print('6WGL heavy',refH);print('6WGL light',refL)
