import gzip,json,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO
p=Path('analysis/raw')
ccd=MMCIF2Dict(str(p/'STI.cif')); i=ccd['_pdbx_chem_comp_descriptor.type'].index('InChIKey'); key=ccd['_pdbx_chem_comp_descriptor.descriptor'][i]; pub=json.loads((p/'imatinib.json').read_text())['PropertyTable']['Properties'][0]; assert pub['InChIKey']==key; print('STI PubChem identity',pub['CID'],key)
ref=SeqIO.read(p/'P00519.fasta','fasta'); d=MMCIF2Dict(str(p/'2HYY.cif')); seq=d['_entity_poly.pdbx_seq_one_letter_code_can'][0].replace('\n',''); piece=str(ref.seq[227:500]); print('2HYY/reference sequence lengths and differences',len(seq),len(piece),[(i+228,a,b) for i,(a,b) in enumerate(zip(seq,piece)) if a!=b]);print('T315 and DFG:',[(i,piece[i-228]) for i in (315,381,382,383)])
P=MMCIFParser(QUIET=True); structs={x:P.get_structure(x,str(p/f'{x}.cif'))[0] for x in ('2HYY','2GQG','1IEP')};
comparator=structs['2GQG']['A']; print('2GQG modified residues',[(r.id,r.resname) for r in comparator if r.resname=='PTR'])
def align(c):
 ids=[i for i in list(range(240,273))+list(range(300,361)) if i in c and i in comparator and c[i].resname==comparator[i].resname]; A=np.array([c[i]['CA'].coord for i in ids]); B=np.array([comparator[i]['CA'].coord for i in ids]); a=A.mean(0);b=B.mean(0); u,s,v=np.linalg.svd((A-a).T@(B-b)); rot=u@np.diag([1,1,np.linalg.det(u@v)])@v; f=lambda x:(x-a)@rot+b; return f,len(ids),np.sqrt(np.mean(np.sum((f(A)-B)**2,1)))
def norm(a,b): return float(np.linalg.norm(a-b))
for x,s in structs.items():
 dat=MMCIF2Dict(str(p/f'{x}.cif')); print(x,dat['_exptl.method'],dat['_refine.ls_d_res_high'],dat['_refine.ls_R_factor_R_free']);
 for c in s:
  if not all(i in c for i in (271,286,381,382,383)):continue
  lig=[r for r in c if r.resname in ['STI','1N1']]; f,n,rms=align(c)
  phe_ring=['CG','CD1','CD2','CE1','CE2','CZ']; asp=['OD1','OD2']; cent=lambda r,atoms:np.mean([r[a].coord for a in atoms],0)
  print(c.id,'core n/RMSD',n,round(rms,2),'DFG-Asp carboxyl centroid displacement',round(norm(f(cent(c[381],asp)),cent(comparator[381],asp)),2),'DFG-Phe ring centroid displacement',round(norm(f(cent(c[382],phe_ring)),cent(comparator[382],phe_ring)),2),'Lys271 NZ to nearest Asp oxygen',round(min(norm(c[271]['NZ'].coord,c[381][a].coord) for a in asp),2))
  if not lig:continue
  la=[a for a in lig[0] if a.element!='H']; aa=[a for r in c if r.id[0]==' ' for a in r if a.element!='H']; dist=cdist([a.coord for a in la],[a.coord for a in aa]); rs={}; polar=[]
  for i,j in zip(*np.where(dist<=4)):
   r=aa[j].parent; k=(r.resname,r.id[1]); rs[k]=min(rs.get(k,100),dist[i,j]);
   if la[i].element in 'NO' and aa[j].element in 'NO' and dist[i,j]<=3.5: polar.append((la[i].name,k,aa[j].name,round(dist[i,j],2)))
  print('contacts',sorted([(k,round(v,2)) for k,v in rs.items()],key=lambda x:x[0][1]));print('polar pairs <=3.5A',polar)
  # In the aligned comparator, identify the part of the ligand that overlaps the Phe that has moved.
  dist=cdist(f(np.array([a.coord for a in la])),[comparator[382][a].coord for a in phe_ring]); print('closest virtual STI to DFG-Phe ring in 2GQG',la[np.unravel_index(dist.argmin(),dist.shape)[0]].name,round(dist.min(),2))
print('STI density fit (chain, occupancy, RSCC, RSR)',[(a.attrib['chain'],a.attrib['avgoccu'],a.attrib['rscc'],a.attrib['rsr']) for a in ET.parse(gzip.open(p/'2hyy_validation.xml.gz')).getroot() if a.attrib.get('resname')=='STI'])
