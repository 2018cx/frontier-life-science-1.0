"""Direct coordinate overlap between deposited CGRP and 6UMG Fab models."""
from pathlib import Path
from Bio.PDB import MMCIFParser, Superimposer
from scipy.spatial.distance import cdist
import numpy as np, pandas as pd, json
root=Path('/app/data/raw/structures')
def load(pid):
 return MMCIFParser(QUIET=True).get_structure(pid,root/(pid+'.cif'))[0]
def atoms(group):
 out=[]
 for r in group:
  if r.id[0]!=' ':continue
  for a in r:
   if a.element=='H':continue
   out.append((r.parent.id,r.id[1],r.resname,a.name,a.coord))
 return out
ab=load('6UMG'); pep=load('7KNU')
fit=[(ab['C'][i]['CA'],pep['R'][i]['CA']) for i in range(33,131) if i in ab['C'] and i in pep['R'] and 'CA' in ab['C'][i] and 'CA' in pep['R'][i]]
sup=Superimposer();sup.set_atoms([v[0] for v in fit],[v[1] for v in fit])
print('ECD fit',len(fit),'matched CA atoms; RMSD',sup.rms,'angstrom')
sup.apply(pep)
pa=atoms(pep['P'])
for copies in [[('C','R','H','L')],[('c','r','h','l')]]:
 print('crystal copy',copies)
 out=[]
 for aa_ch in ['H','L']:
  aa=atoms(ab[aa_ch]);mat=cdist(np.array([v[4] for v in pa]),np.array([v[4] for v in aa]))
  for i,j in zip(*np.where(mat<4.0)):
   out.append({'peptide_chain':pa[i][0],'peptide_resnum':pa[i][1],'peptide_residue':pa[i][2],'peptide_atom':pa[i][3],'antibody_chain':aa[j][0],'antibody_resnum':aa[j][1],'antibody_residue':aa[j][2],'antibody_atom':aa[j][3],'distance_A':float(mat[i,j])})
 df=pd.DataFrame(out).sort_values('distance_A');df.to_csv('/app/analysis/tables/7KNU_6UMG_heavy_atom_overlap.tsv',sep='\t',index=False)
 print('heavy atoms <4A',len(df),'atoms <3A',sum(df.distance_A<3),'atoms <2A',sum(df.distance_A<2),'min',df.distance_A.min())
 print('affected peptide residues',sorted(set(df.peptide_residue+df.peptide_resnum.astype(str))))
 print(df.head(15).to_string(index=False))
 # Only unambiguous heavy CDR loops from original analysis, require <4
 loops={'H':[(26,35),(50,58),(95,114)],'L':[(24,34),(50,56),(89,97)]}
 select=df[df.apply(lambda q:any(q.antibody_chain==ch and a<=q.antibody_resnum<=b for ch,rr in loops.items() for a,b in rr),axis=1)]
 print('CDR-only overlap',len(select),'atom pairs; minimum',select.distance_A.min())
 print('CDR-only peptide residues',sorted(set(select.peptide_residue+select.peptide_resnum.astype(str))))
 print('CDR-only antibody residues',sorted(set(select.antibody_chain+' '+select.antibody_residue+select.antibody_resnum.astype(str))))
 # wild-type CGRP contacting receptor at <=4A in its own crystal frame
 own=load('7KNU');pr=atoms(own['P']);rr=atoms(own['R']);mat=cdist(np.array([v[4] for v in pr]),np.array([v[4] for v in rr]));res=set()
 for i,j in zip(*np.where(mat<=4)):
  res.add((pr[i][1],pr[i][2],rr[j][1],rr[j][2],float(mat[i,j])))
 lig=pd.DataFrame(res,columns=['peptide_resnum','peptide_residue','receptor_resnum','receptor_residue','distance_A'])
 allmat=cdist(np.array([v[4] for v in pr]),np.array([v[4] for v in rr])); native=[]
 for i,j in zip(*np.where(allmat<=5)):
  native.append({'peptide_resnum':pr[i][1],'peptide_residue':pr[i][2],'receptor_resnum':rr[j][1],'receptor_residue':rr[j][2],'min_heavy_atom_distance_A':float(allmat[i,j])})
 native=pd.DataFrame(native).drop_duplicates();native.to_csv('/app/analysis/tables/7KNU_native_CALCRL_contacts_corrected.tsv',sep='\t',index=False)
 print('Own-frame CGRP-CALCRL contact counts at 5A',len(native),'residues',native.receptor_resnum.nunique())
 minima=native.groupby(['peptide_resnum','peptide_residue','receptor_resnum','receptor_residue'],as_index=False).min()
 minima.to_csv('/app/analysis/tables/7KNU_native_CALCRL_residue_minima.tsv',sep='\t',index=False)
 shared=sorted(set(native.receptor_resnum)&set(pd.read_csv('/app/analysis/tables/6UMG_epitope.tsv',sep='\t').query('receptor_chain == "C"').receptor_residue.str.extract(r'(\d+)')[0].astype(int)))
 print('Shared CGRP-contact and erenumab-contact CALCRL residues',len(shared),shared)
 lig=lig[lig.peptide_resnum.isin(set(select.peptide_resnum))][['peptide_resnum','peptide_residue','receptor_resnum','receptor_residue','distance_A']].drop_duplicates()
 lig.to_csv('/app/analysis/tables/CGRP_native_contacts_overlapping_Fab.tsv',sep='\t',index=False)
 print('peptide native contacts with Fab overlap residues',sorted(set(lig.peptide_residue.str.cat(lig.peptide_resnum.astype(str)))))
 print('min distance of an erenumab-contact receptor residue to wild-type peptide')
 epit=pd.read_csv('/app/analysis/tables/6UMG_epitope.tsv',sep='\t')
 ca=atoms(ab['C']);mat=cdist(np.array([v[4] for v in pa]),np.array([v[4] for v in ca]))
 near=[]
 for n in sorted(epit[epit.receptor_chain=='C'].receptor_residue.str.extract(r'(\d+)')[0].astype(int)):
  ix=[i for i,v in enumerate(ca) if v[1]==n]
  if not ix: continue
  js=np.where(mat[:,ix].min(axis=1)<=4)[0]
  for j in js: near.append({'receptor_resnum':n,'peptide_resnum':pa[j][1],'peptide_residue':pa[j][2],'distance_A':float(mat[j,ix].min())})
 near=pd.DataFrame(near).drop_duplicates();near.to_csv('/app/analysis/tables/CGRP_contacts_erenumab_epitope.tsv',sep='\t',index=False)
 print(near[['peptide_residue','peptide_resnum']].drop_duplicates().to_dict('records'),'residues',sorted(near.receptor_resnum.unique()))
 if copies[0][0]=='C':
  sr_path=Path('/app/analysis/tables/structure_results.json');sr=json.loads(sr_path.read_text())
  sr['CGRP_Fab_pose_compatibility']={'ECD_fit_CA_n':len(fit),'ECD_fit_rmsd_A':float(sup.rms),'Fab_CDR_atom_pairs_lt4A':len(select),'Fab_CDR_atom_pairs_lt3A':int(sum(select.distance_A<3)),'Fab_CDR_atom_pairs_lt2A':int(sum(select.distance_A<2)),'minimum_heavy_atom_distance_A':float(select.distance_A.min()),'CGRP_residues_with_CDR_overlap':sorted(set(select.peptide_residue+select.peptide_resnum.astype(str))),'CALCRL_shared_CGRP_and_Fab_contact_residues':shared}
  sr['Phe37_native_receptor_contacts']=minima[minima.peptide_resnum==37].rename(columns={'receptor_resnum':'receptor_residue_number','receptor_residue':'receptor_residue_name'}).to_dict('records')
  sr_path.write_text(json.dumps(sr,indent=2))
