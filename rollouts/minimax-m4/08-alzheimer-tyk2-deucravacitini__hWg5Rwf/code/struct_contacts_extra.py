from Bio.PDB import PDBParser
import numpy as np,pandas as pd
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
rows=[]
for acc,lig in [('4OLI','2TT'),('4WOV','3SM'),('3ZON','IK1')]:
 s=PDBParser(QUIET=True).get_structure(acc,f'/app/data/raw/pdb/{acc}.pdb')
 for c in s.get_chains():
  for lr in [r for r in c if r.resname==lig]:
   prot=[r for r in c if r.id[0]==' ' and r.resname in AA3];contacts={}
   for la in lr.get_atoms():
    if la.element=='H':continue
    for pa in [a for r in prot for a in r.get_atoms() if a.element!='H']:
     d=np.linalg.norm(la.coord-pa.coord)
     if d<=4:contacts.setdefault((pa.get_parent().id[1],pa.get_parent().resname),[]).append(d)
   for (num,name),v in contacts.items():rows.append({'pdb':acc,'chain':c.id,'ligand':lig,'resnum':num,'resname':name,'min_distance_A':min(v),'n_pairs':len(v)})
r=pd.DataFrame(rows);r.to_csv('/app/analysis/tables/pdb_extra_contact_residues.csv',index=False)
for (a,c,l),x in r.groupby(['pdb','chain','ligand']):print(a,c,l,len(x),','.join(f'{n}{i}' for i,n in zip(x.resnum,x.resname)))
