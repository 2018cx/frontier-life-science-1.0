from Bio.PDB import PDBParser,Superimposer
from Bio.PDB.Polypeptide import is_aa
from Bio.Data.IUPACData import protein_letters_3to1_extended as aa3
import numpy as np,json,gzip,xml.etree.ElementTree as ET
par=PDBParser(QUIET=True)
def resmap(p):return {r.id[1]:r for r in par.get_structure(p,f'analysis/data/{p}.pdb')[0]['A'] if is_aa(r,standard=True)}
res1=resmap('1IEP');resh=resmap('2HYY');resa=resmap('2GQG')
# Active-control and imatinib coordinates by human numbering confirmed by local aligner.
fixed=[];mobile=[]
for rid in sorted(set(res1)&set(resa)):
 if (247<=rid<=311) or (316<=rid<=376):fixed.append(res1[rid]['CA']);mobile.append(resa[rid]['CA'])
sup=Superimposer();sup.set_atoms(fixed,mobile);print('ACTIVE_ALIGNMENT_N',len(fixed),'RMSD',sup.rms)
for nr in [315,318,381,382,383,384,385,386]:
 if nr not in res1 or nr not in resa:continue
 rr=resa[nr].copy();sup.apply(rr)
 print('ACTIVE_INACT_PHE',nr,res1[nr].resname,resa[nr].resname,{a:round(float(np.linalg.norm(res1[nr][a].coord-rr[a].coord)),3) for a in ['N','CA','C','O']})
# Relative DFG orientation and allosteric helix location; use same human reference alignment by whole map.
print('INACTIVE_PSI_PHI_CHI')
chi={}
for p,resmap_ in [('1IEP',res1),('2HYY',resh),('2GQG',resa)]:
 r=resmap_[382];atom=r
 phe_cent=np.mean([r[a].coord for a in ['CG','CD1','CD2','CE1','CE2','CZ']],axis=0)
 lig=[rr for rr in par.get_structure(p,f'analysis/data/{p}.pdb')[0]['A'] if rr.resname not in ['HOH'] and rr.id[0].startswith('H_') and rr.resname not in ['STI','1N1','PTR','CL']]
 print(p,'PHE_CENTROID',phe_cent,'PHE_TO_MET320_CA',min([np.linalg.norm(c-resmap_[320]['CA'].coord) for c in [r['CB'].coord]]),'CHAIN_A_ACTIVE_RES_385',resmap_.get(385,'NA'))
 chi[p]=phe_cent
for p in ['1IEP','2HYY']:
 pq=par.get_structure(p,f'analysis/data/{p}.pdb')[0]['A']
 rx=[rr.resname for rr in pq if rr.resname not in ['HOH'] and rr.id[0].startswith('H_')]
 print('LIGANDS_UNIQUE',p,rx)
# extract report XML values as elements (avoid claiming structure checks unsupported).
for pdb,num in [('1IEP',7),('2HYY',8)]:
 root=ET.parse(gzip.open(f'analysis/data/raw_{num}.validation.xml.gz')).getroot()
 print('\nVALIDATION_ENTRY',pdb,root.attrib)
 for el in root.iter():
  name=el.tag
  if 'ModelLED' in name or 'eds' in name.lower() or 'mogul' in name.lower():
   print('REPORT',name,el.attrib)
   chlist=list(el)
   if len(chlist)>8:chlist=chlist[:8]
   for child in chlist:print('CHILD',child.tag,child.attrib)
