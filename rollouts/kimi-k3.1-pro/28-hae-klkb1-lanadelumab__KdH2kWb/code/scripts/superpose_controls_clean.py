"""Coordinates-only control. Fit solely the intact deposited KLKB1 chain; do not fit the bound peptide."""
from pathlib import Path
import gemmi,numpy as np,pandas as pd
out=Path('/app/analysis')
ref=gemmi.read_structure('/app/data/structures/4OGY.cif');ref.setup_entities();ref.remove_waters()
control=gemmi.read_structure('/app/data/structures/5F8Z.cif');control.setup_entities();control.remove_waters()
# `subchain A` is the entire chain-A polypeptide in each model as assigned by setup_entities.
target_rows=[r for r in ref[0]['A'] if r.entity_type==gemmi.EntityType.Polymer and len(r['CA'])>=1]
control_rows=[r for r in control[0]['A'] if r.entity_type==gemmi.EntityType.Polymer and len(r['CA'])>=1]
print('polypeptide/CA atom counts',len(target_rows),len(control_rows))
assert len(target_rows)==len(control_rows)==239
# Unique label_seq contains 1..239 despite insertion/deletion codes in auth_seq_id; target/model are
# identical in length, and raw entity-polymer sequences share 235/239 identities.
target_ca=np.array([list(r['CA'][0].pos) for r in target_rows]); control_ca=np.array([list(r['CA'][0].pos) for r in control_rows])
a=control_ca.mean(0);b=target_ca.mean(0);u,s,vt=np.linalg.svd((control_ca-a).T@(target_ca-b));rotation=u@vt
if np.linalg.det(rotation)<0:u[:,-1]=-u[:,-1];rotation=u@vt
transform=lambda x:(np.asarray(x)-a)@rotation+b
rmsd=np.sqrt(np.mean(np.sum((transform(control_ca)-target_ca)**2,axis=1)))
print('KLKB1 target-only CA aligned N=239, RMSD=',rmsd)
assert rmsd<3
rows=[]
for protein_chain,heavy,light in [('A','H','L'),('B','M','N')]:
 ab_atoms=[x for chain in [heavy,light] for r in ref[0][chain] if r.entity_type==gemmi.EntityType.Polymer for x in r.first_conformer() if x.element!=gemmi.Element('H')]
 pep=[r for r in control[0]['B'] if r.entity_type==gemmi.EntityType.Polymer and 1<=r.seqid.num<=10]
 print('peptide chain B polymer residues',[(r.name,r.seqid.num) for r in pep])
 for res in pep:
  for atom in res.first_conformer():
   if atom.element==gemmi.Element('H'):continue
   p=transform(list(atom.pos));dmin=min(np.linalg.norm(p-np.array(list(other.pos))) for other in ab_atoms)
   rows.append({'complex':protein_chain+'-'+heavy+light,'peptide_res':f'{res.name}{res.seqid.num}','peptide_atom':atom.name,'min_distance_A':dmin,'x':p[0],'y':p[1],'z':p[2]})
df=pd.DataFrame(rows);df.to_csv(out/'tables'/'peptide_antibody_overlap.tsv',sep='\t',index=False)
pd.DataFrame([{'target_pdb':'4OGY','control_pdb':'5F8Z','matched_CA_residues':239,'target_only_CA_RMSD_A':rmsd,'fit_method':'Kabsch on deposited entity label_seq (1-239), no peptide or antibody fitting'}]).to_csv(out/'tables'/'peptide_superposition_summary.tsv',sep='\t',index=False)
print(df.groupby(['complex','peptide_res'])['min_distance_A'].agg(['min','count']).to_string())
for name,g in df.groupby('complex'):
 print(name,'n_atom',len(g),'n_atom<=2.5',sum(g.min_distance_A<=2.5),'n_atom<=3',sum(g.min_distance_A<=3),'n_overlap_residues<=3',len(g[g.min_distance_A<=3].peptide_res.unique()),'residues<=3',g[g.min_distance_A<=3].peptide_res.unique())
