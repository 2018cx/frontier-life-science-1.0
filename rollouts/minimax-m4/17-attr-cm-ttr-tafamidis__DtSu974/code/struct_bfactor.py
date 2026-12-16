from Bio.PDB.MMCIFParser import MMCIFParser
import glob,os,pandas as pd,numpy as np
rows=[]
for f in sorted(glob.glob('/app/data/raw/pdb/assembly/*.cif')):
 pdb=os.path.basename(f).split('-')[0]; s=MMCIFParser(QUIET=True).get_structure(pdb,f)
 for c in s[0]:
  for r in c:
   if r.resname!='3MI': continue
   lig=[a for a in r.get_atoms() if a.element!='H']
   prot=[a for a in s[0].get_atoms() if a.element!='H' and a.get_parent().resname not in ('3MI','HOH','W')]
   rows.append({'pdb':pdb,'chain':c.id,'ligand_mean_B':np.mean([a.bfactor for a in lig]),'ligand_median_B':np.median([a.bfactor for a in lig]),'protein_mean_B':np.mean([a.bfactor for a in prot]),'protein_median_B':np.median([a.bfactor for a in prot]),'ligand_occupancy_mean':np.mean([a.occupancy for a in lig]),'n_atoms':len(lig)})
df=pd.DataFrame(rows);df.to_csv('/app/analysis/tables/tafamidis_bfactor.tsv',sep='\t',index=False);print(df.to_string(index=False))
