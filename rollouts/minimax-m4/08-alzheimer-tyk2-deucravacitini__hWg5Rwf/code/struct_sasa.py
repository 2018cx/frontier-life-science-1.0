from Bio.PDB import PDBParser,Structure,Model,Chain,Residue
from Bio.PDB.SASA import ShrakeRupley
import copy,pandas as pd
rows=[]
for acc,lig in [('6NZP','LB7'),('6NZQ','LB4'),('6NZR','LAJ')]:
 s=PDBParser(QUIET=True).get_structure(acc,'/app/data/raw/pdb/'+acc+'.pdb');ShrakeRupley().compute(s,level='A')
 for c in s.get_chains():
  for r in c:
   if r.resname!=lig:continue
   st=Structure.Structure('x');m=Model.Model(0);ch=Chain.Chain('L');rr=Residue.Residue(r.id,r.resname,r.segid);ch.add(rr)
   for a in r.get_atoms():
    if a.element!='H':rr.add(copy.copy(a))
   m.add(ch);st.add(m);ShrakeRupley().compute(st,level='A');iso=sum(a.sasa for a in rr.get_atoms());comp=sum(a.sasa for a in r.get_atoms() if a.element!='H');rows.append({'pdb':acc,'chain':c.id,'ligand':lig,'isolated_SASA_A2':iso,'complex_SASA_A2':comp,'buried_fraction':1-comp/iso})
pd.DataFrame(rows).to_csv('/app/analysis/tables/pdb_ligand_sasa.csv',index=False);print(pd.DataFrame(rows).to_string(index=False))
