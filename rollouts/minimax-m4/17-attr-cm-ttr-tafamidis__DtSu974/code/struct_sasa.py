from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from Bio.PDB.Residue import Residue
import glob,os,copy,pandas as pd,numpy as np
rows=[]
for f in sorted(glob.glob('/app/data/raw/pdb/assembly/*.cif')):
 pdb=os.path.basename(f).split('-')[0]
 s=MMCIFParser(QUIET=True).get_structure(pdb,f)
 # remove waters for SASA, retain protein+ligand
 for model in s:
  for chain in model:
   for res in list(chain):
    if res.id[0]=='W': chain.detach_child(res.id)
 sr=ShrakeRupley(); sr.compute(s,level='A')
 for model in s:
  for chain in model:
   for res in chain:
    if res.resname!='3MI': continue
    lig_sasa=sum(a.sasa for a in res.get_atoms())
    # isolated ligand
    st=Structure('lig'); m=Model(0); c=Chain('L'); r=Residue(('H_3MI',res.id[1],' '),res.resname,'')
    for a in res.get_atoms():
     from Bio.PDB.Atom import Atom
     r.add(Atom(a.get_name(),a.coord,a.bfactor,a.occupancy,a.altloc,a.fullname,a.serial_number,a.element))
    c.add(r);m.add(c);st.add(m); ShrakeRupley().compute(st,level='A'); iso=sum(a.sasa for a in st.get_atoms())
    rows.append({'pdb':pdb,'chain':chain.id,'ligand_sasa_complex':lig_sasa,'ligand_sasa_isolated':iso,'buried_sasa':iso-lig_sasa,'buried_fraction':(iso-lig_sasa)/iso if iso else np.nan})
df=pd.DataFrame(rows);df.to_csv('/app/analysis/tables/tafamidis_sasa.tsv',sep='\t',index=False);print(df.to_string(index=False))
