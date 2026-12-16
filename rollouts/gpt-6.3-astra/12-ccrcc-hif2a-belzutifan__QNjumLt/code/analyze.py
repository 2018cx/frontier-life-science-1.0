import openpyxl, numpy as np
from scipy import stats
from Bio.PDB import MMCIFParser, NeighborSearch
from pathlib import Path
for fname in ['/app/data/raw/JCI201639.sdval.xlsx','/app/data/raw/JCI204613.sdval.xlsx']:
 w=openpyxl.load_workbook(fname,data_only=True)
 print('\nWORKBOOK',Path(fname).name)
 print('sheets:',', '.join(w.sheetnames))
 if 'Figure 3' in w.sheetnames:
  s=w['Figure 3']
  for r in [11,15]:
   vals=[s.cell(r,c).value for c in range(2,14)]
   groups=[np.array([x for x in vals[i:i+3] if isinstance(x,(int,float))]) for i in range(0,12,3)]
   print('Fig3',chr(65+r-1),'group means SD n (EV,SOCS3,SOCS3+GFP,SOCS3+HIF2):',[(round(x.mean(),3),round(x.std(ddof=1),3),len(x)) for x in groups])
   print('HIF2 vs GFP relative increase %',round((groups[3].mean()/groups[2].mean()-1)*100,1))
 if 'Figure 1' in w.sheetnames:
  s=w['Figure 1']
  for r in [9,10,11,12]:
   vals=[s.cell(r,c).value for c in range(2,8)]
   a=np.array(vals[:3]); b=np.array(vals[3:])
   print('Fig1L row',r, 'means EV/HIF2 WT',round(a.mean(),3),round(b.mean(),3),'HIF2 rescue fold',round(b.mean()/a.mean(),2))
# structure direct contact counts
p=MMCIFParser(QUIET=True).get_structure('7W80','/app/analysis/structures/7W80.cif')
model=p[0]
lig=[a for a in model.get_atoms() if a.get_parent().resname not in ('HOH','DMS') and a.element not in ('H','D') and a.get_parent().id[0]!=' ']
# find ligand residue
for res in model.get_residues():
 if res.id[0]!=' ' and res.resname not in ('HOH','DMS'):
  print('ligand',res.resname,res.id,'atoms',len(list(res.get_atoms())))
  la=list(res.get_atoms())
  for ch in model:
   if ch.id in ('A','B'):
    hits={}
    for a in la:
     for b in ch.get_atoms():
      d=a-b
      if d<4.0: hits[b.get_parent().resname+str(b.get_parent().id[1])]=min(hits.get(b.get_parent().resname+str(b.get_parent().id[1]),99),d)
    print('chain',ch.id,'contact residues <4A',len(hits),sorted((k,round(v,2)) for k,v in hits.items()))
