"""Direct, unmodified PDB coordinates; pairwise all-heavy-atom interface contacts."""
import gemmi, numpy as np, pandas as pd, pathlib, collections, itertools, math
out=pathlib.Path('/app/analysis');out.joinpath('tables').mkdir(exist_ok=True)
complexes=[('4OGX','A','H','L'),('4OGY','A','H','L'),('4OGY','B','M','N')]
summary=[];all_contacts=[]
for pdb,t,h,l in complexes:
 s=gemmi.read_structure('/app/data/structures/'+pdb+'.cif');s.setup_entities();s.remove_waters();s.remove_ligands_and_waters()
 model=s[0]
 chains={c.name:[r for r in c if r.entity_type==gemmi.EntityType.Polymer] for c in model}
 atoms={ch:[(r,a) for r in rs for a in r if a.element!=gemmi.Element('H') and a.occ>0] for ch,rs in chains.items()}
 for x in [t,h,l]:
  if x not in atoms: print('WARNING missing chain',x)
 # choose first conformer; coordinates are orthogonal unit cell positions
 pos={ch:np.array([list(a.pos) for r,a in ats]) for ch,ats in atoms.items() if ats}
 dist=np.sqrt(((pos[t][:,None,:]-np.vstack([pos[h],pos[l]]))[None,:,:] if False else np.zeros((1,1)))) if False else None
 def contact_pairs(c1,c2,cutoff=4.5):
  distances=np.sqrt(((pos[c1][:,None,:]-pos[c2][None,:,:])**2).sum(axis=2))
  pairs=[]
  for i,j in np.argwhere(distances<=cutoff):
   r1,a1=atoms[c1][i];r2,a2=atoms[c2][j]
   pairs.append({'pdb':pdb,'target_chain':t,'heavy_chain':h,'light_chain':l,'cutoff_A':cutoff,
      'target_res':f'{r1.name}{r1.seqid.num}','target_num':r1.seqid.num,'target_atom':a1.name,
      'antibody_chain':c2,'antibody_res':f'{r2.name}{r2.seqid.num}','antibody_num':r2.seqid.num,
      'antibody_atom':a2.name,'distance_A':round(float(distances[i,j]),3)})
  return pairs
 pairs=sum([contact_pairs(c,4.5) for c in []],[]) if False else contact_pairs(t,h)+contact_pairs(t,l)
 all_contacts+=pairs
 df=pd.DataFrame(pairs)
 epitope=sorted(set(df.target_num));paratope=sorted(set((x['antibody_chain'],x['antibody_res']) for x in pairs))
 summary.append({'pdb':pdb,'complex':t+'-'+h+l,'atom_pairs_le4.5A':len(pairs),'epitope_residues_le4.5A':len(epitope),
                 'heavy_contact_residues':sum(x[0]==h for x in paratope),'light_contact_residues':sum(x[0]==l for x in paratope),
                 'target_residues':','.join(str(x) for x in epitope)})
 print('\n###',pdb,t,h,l,'atom contacts',len(pairs),'target interface',len(epitope),'paratope residues',len(paratope))
 print('Epitope:',df[['target_res','target_num']].drop_duplicates().sort_values('target_num').target_res.tolist())
 print('Paratope H:',sorted(set(x['antibody_res'] for x in paratope if x['antibody_chain']==h)))
 print('Paratope L:',sorted(set(x['antibody_res'] for x in paratope if x['antibody_chain']==l)))
 # closest approach by target residue
 closest=df.groupby(['target_num','target_res'],as_index=False).distance_A.min()
 print(closest.to_string(index=False))
 for site in [434,483,578]:
  if not any(r.seqid.num==site for r in chains[t]):
   print('catalytic residue absent',site);continue
  res=next(r for r in chains[t] if r.seqid.num==site)
  site_atoms=[(r,a) for r,a in atoms[t] if r is res]
  for c in [h,l]:
   dmin=999; pair=None
   for r1,a1 in site_atoms:
    for r2,a2 in atoms[c]:
     d=a1.pos.dist(a2.pos)
     if d<dmin:dmin=d;pair=(a1.name,r2.name,r2.seqid.num,a2.name)
   print('min_distance catalytic',site,target if False else t,'to',c,round(dmin,3),pair)
  row={'pdb':pdb,'complex':t+'-'+h+l,'site':site,'closest_H_A':min(a1.pos.dist(a2.pos) for r1,a1 in site_atoms for r2,a2 in atoms[h]),
       'closest_L_A':min(a1.pos.dist(a2.pos) for r1,a1 in site_atoms for r2,a2 in atoms[l])}
  print('CATALYTIC_DISTANCE',row)
 # loop / subchain mapping diagnostic
 print('Assigned subchains:',[(x.name,[(str(r),r.subchain) for r in list(x)[:1]]) for x in model])
 # unbound antibody counterfactual nearest model residue distances target to target chains
 negdf=contact_pairs_chars=None
 for other in [t,h,l]:
  distances=np.sqrt(((pos[t][:,None,:]-pos[other][None,:,:])**2).sum(axis=2)) if True else None
 pd.DataFrame(pairs).to_csv(out/'tables'/f'{pdb}_{t}_atom_contacts.tsv',sep='\t',index=False)
pd.DataFrame(all_contacts).to_csv(out/'tables'/'antibody_target_contacts.tsv',sep='\t',index=False)
pd.DataFrame(summary).to_csv(out/'tables'/'interface_summary.tsv',sep='\t',index=False)
# CDR definitions are canonical IMGT metadata from coordinate entity annotations; computed sequence segments, not a new annotation
for pdb,eid in [('4OGY','2'),('4OGY','3')]:
 import json
 d=json.load(open(f'/app/data/structures/{pdb}_{eid}.json'))
 print('\nAntibody annotation keys',pdb,eid,[x for x in d if 'feature' in x or 'annotation' in x])
 print('features',d.get('rcsb_polymer_entity_feature'))
