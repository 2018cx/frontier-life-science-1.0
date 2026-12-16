from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
import numpy as np,pandas as pd,copy
rows=[]
for pdb in ['1F41','3TCT','4HIS','6E72','6E74','6E77','6E6Z','6FFT']:
 s=MMCIFParser(QUIET=True).get_structure(pdb,f'/app/data/raw/pdb/assembly/{pdb}-assembly1.cif'); m=s[0]
 # protein only
 for c in m:
  for r in list(c):
   if r.id[0]!=' ': c.detach_child(r.id)
 chains=list(m)
 pairs=[]
 for i,a in enumerate(chains):
  for b in chains[i+1:]:
   A=[x for x in a.get_atoms() if x.element!='H']; B=[x for x in b.get_atoms() if x.element!='H']
   if not A or not B: continue
   # residue contacts within 4.5A
   ra={r.id[1]:r for r in a if r.id[0]==' '}; rb={r.id[1]:r for r in b if r.id[0]==' '}
   contacts=[]
   for i1,r1 in ra.items():
    for i2,r2 in rb.items():
     d=min(np.linalg.norm(x.coord-y.coord) for x in r1.get_atoms() if x.element!='H' for y in r2.get_atoms() if y.element!='H')
     if d<4.5: contacts.append((i1,i2,d))
   pairs.append({'pdb':pdb,'chain_a':a.id,'chain_b':b.id,'n_residue_contacts':len(contacts),'min_distance':min([x[2] for x in contacts]) if contacts else np.nan})
 # SASA protein
 ShrakeRupley().compute(s,level='A')
 total=sum(a.sasa for a in s.get_atoms() if a.element!='H')
 rows.append({'pdb':pdb,'n_chains':len(chains),'total_protein_SASA':total,'interchain_contacts_total':sum(x['n_residue_contacts'] for x in pairs),'interchain_pairs':len(pairs)})
 pd.DataFrame(pairs).to_csv(f'/app/analysis/tables/interface_pairs_{pdb}.tsv',sep='\t',index=False)
df=pd.DataFrame(rows);df.to_csv('/app/analysis/tables/interface_summary.tsv',sep='\t',index=False);print(df.to_string(index=False))
