from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
import numpy as np,pandas as pd,os,copy
maxasa={'ALA':129,'ARG':274,'ASN':195,'ASP':193,'CYS':167,'GLN':225,'GLU':223,'GLY':104,'HIS':224,'ILE':197,'LEU':201,'LYS':236,'MET':224,'PHE':240,'PRO':159,'SER':155,'THR':172,'TRP':285,'TYR':263,'VAL':174}
def load(pdb):
 s=MMCIFParser(QUIET=True).get_structure(pdb,f'/app/data/raw/pdb/assembly/{pdb}-assembly1.cif')
 return s
for pdb in ['1F41','3TCT']:
 orig=load(pdb)
 # protein-only copy for SASA
 s=copy.deepcopy(orig)
 for m in s:
  for c in m:
   for r in list(c):
    if r.id[0]!=' ': c.detach_child(r.id)
 ShrakeRupley().compute(s,level='R')
 model=orig[0]; smodel=s[0]
 allatoms=[a for a in model.get_atoms() if a.element!='H']
 ligatoms=[a for a in allatoms if a.get_parent().resname=='3MI']
 protatoms=[a for a in allatoms if a.get_parent().resname!='3MI']
 rows=[]
 for c in model:
  sc=smodel[c.id]
  for r in c:
   if r.id[0]!=' ': continue
   sr=sc[r.id]
   pos=r.id[1]
   dlig=min(np.linalg.norm(a.coord-b.coord) for a in r.get_atoms() if a.element!='H' for b in ligatoms) if ligatoms else np.nan
   other=[a for a in protatoms if a.get_parent().get_parent().id!=c.id]
   dint=min(np.linalg.norm(a.coord-b.coord) for a in r.get_atoms() if a.element!='H' for b in other)
   sasa=float(getattr(sr,'sasa',np.nan)); rel=sasa/maxasa.get(r.resname,np.nan)
   rows.append({'pdb':pdb,'chain':c.id,'pos':pos,'resname':r.resname,'sasa':sasa,'rel_sasa':rel,'dist_ligand':dlig,'dist_other_chain':dint})
 df=pd.DataFrame(rows); df.to_csv(f'/app/analysis/tables/struct_residue_metrics_{pdb}.tsv',sep='\t',index=False)
 print('\n',pdb,df.shape); print(df.groupby('pos').agg(n=('chain','size'),rel_sasa=('rel_sasa','mean'),dist_ligand=('dist_ligand','min'),dist_other_chain=('dist_other_chain','min')).head())
