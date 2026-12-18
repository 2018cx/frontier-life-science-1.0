import gemmi,numpy as np,pandas as pd,pathlib
out=pathlib.Path('/app/analysis');out.joinpath('tables').mkdir(exist_ok=True)
# Compare only residues with author UniProt numbering minus 375 for inhibitor model
ref=gemmi.read_structure('/app/data/structures/4OGY.cif');ref.setup_entities();ref.remove_waters()
def dict_orth(poly,shift=0):return {r.seqid.num+shift:r for r in poly if r.entity_type==gemmi.EntityType.Polymer and len(r['CA'])>0}
refs=dict_seq(ref[0]['A'])
rows=[];summary=[]
def fit(numshift,substrate_block):
 st=gemmi.read_structure('/app/data/structures/5F8Z.cif');st.setup_entities();st.remove_waters()
 mob=dict_seq(st[0]['A'])
 nums=sorted(set(refs)&set(mob)); refca=np.array([list(next(refs[x].first_conformer()) if False else refs[x]['CA'][0].pos) for x in nums]);mobca=np.array([list(mob[x]['CA'][0].pos) for x in nums])
 # use all common residues to reflect observed entire catalytic domain; no docking
 aa=mobca.mean(0);bb=refca.mean(0);u,s,vt=np.linalg.svd((mobca-aa).T@(refca-bb));rot=u@vt
 if np.linalg.det(rot)<0:u[:,-1]=-u[:,-1];rot=u@vt
 trans=lambda x:(np.asarray(x)-aa)@rot+bb
 rmsd=np.sqrt(np.mean(np.sum((trans(mobca)-refca)**2,axis=1)))
 assert 0<rmsd<3, f'Alignment failed: rmsd={rmsd}'; print('successful fit n',len(nums),'rmsd',rmsd); summary.append({'antibody_complex':'4OGY A-HL','control':'5F8Z A','coordinate_label_seq_mapping':'entity_poly.pdbx_seq_one_letter_code_can + SEQRES gaps','n_CA':len(nums),'CA_RMSD_A':rmsd})
 # chain B residues 1-10 peptide (other chem components not included)
 for tchain,hchain in [('A','H'),('B','M')]:
  ab_atoms=[]
  for ch in [hchain]:
   for r in ref[0][ch]:
    if r.entity_type==gemmi.EntityType.Polymer:
     for a in r.first_conformer():
      if a.element!=gemmi.Element('H'):ab_atoms.append(a)
  for r in st[0]['A']:
   if r.entity_type!=gemmi.EntityType.Polymer or r.seqid.num>10:continue
   for a in r.first_conformer():
    if a.element==gemmi.Element('H'):continue
    p=trans(list(a.pos))
    distances=[np.linalg.norm(p-np.array(list(b.pos))) for b in ab_atoms]
    rows.append({'complex':tchain+'-'+hchain+('L' if hchain=='H' else 'N'),'peptide_res':f'{r.name}{r.seqid.num}','peptide_atom':a.name,'min_distance_A':min(distances)})
 return trans
# residue shift isn't needed for number alignment if use coordinate sequence? 4OGY I391 vs 5F8Z I16 => offset+375
fit(375,'B')
r=pd.DataFrame(rows)
r.to_csv(out/'tables'/'peptide_antibody_overlap.tsv',sep='\t',index=False)
pd.DataFrame(summary).to_csv(out/'tables'/'peptide_superposition_summary.tsv',sep='\t',index=False)
print('Superposition:',pd.DataFrame(summary).to_string(index=False))
print('Important overlap parameters: control target alignment only, no docking. Atoms first altloc/au toms MRZ not included in this audit')
print(r.groupby(['complex','peptide_res']).min_distance_A.agg(['min','count']).to_string())
for name,g in r.groupby('complex'):
 print(name,'peptide atoms',len(g),'atom<=2.5A',sum(g.min_distance_A<=2.5),'atom<=3A',sum(g.min_distance_A<=3),'residues with overlap',g[g.min_distance_A<=3].peptide_res.unique())
print('Most buried residue Cys4? target catalytic Ser195 is number 570, not investigated modified mapping')
