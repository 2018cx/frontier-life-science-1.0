import sys, json, copy, os
sys.path.insert(0,'/app/analysis/scripts')
from ligand_from_cif import mol_from_component
from Bio.PDB import PDBParser, Superimposer, ShrakeRupley
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from scipy.spatial.transform import Rotation
from scipy.spatial.distance import cdist
import numpy as np, pandas as pd

RAW='/app/analysis/raw'
parser=PDBParser(QUIET=True)
complexes=[('1EQG','A','COX1'),('1EQG','B','COX1'),('4PH9','A','COX2'),('4PH9','B','COX2'),('4RS0','A','COX2'),('8ET0','A','COX2'),('8ET0','B','COX2')]
substrates=[('1DIY','A','COX1'),('3HS5','A','COX2')]
canonical_sites=[116,120,349,351,352,355,359,385,387,522,523,526,527,530,531]
offset={'4PH9':1}
meta=json.load(open(RAW+'/rcsb_candidate_metadata.json'))
cif_ibp=open(RAW+'/rcsb_IBP.cif').read()

def load(p): return parser.get_structure(p,f'{RAW}/{p}.pdb')
def pdbnum(p,n): return n+offset.get(p,0)
def ligres(model,chain,resname):
    return [r for r in model[chain] if r.resname==resname][0]
def heavy(res): return [a for a in res if a.element!='H']
def coords(res): return np.array([a.coord for a in heavy(res)],float)
def site_atoms(model,p,chain,atom='CA'):
    out=[]
    for n in canonical_sites:
        k=pdbnum(p,n)
        if k in model[chain] and atom in model[chain][k]: out.append(model[chain][k][atom])
    return out
def align(fixed, moving):
    # fixed/moving: (pdb, chain)
    fs=load(fixed[0]); ms=load(moving[0])
    fa=site_atoms(fs[0],fixed[0],fixed[1]); ma=site_atoms(ms[0],moving[0],moving[1])
    # Match by canonical site, not raw residue number.
    fmap={pdbnum(fixed[0],n):n for n in canonical_sites}
    mmap={pdbnum(moving[0],n):n for n in canonical_sites}
    pairs=[(a,b) for a in fa for b in ma if fmap[a.get_parent().id[1]]==mmap[b.get_parent().id[1]]]
    sup=Superimposer(); sup.set_atoms([x[0] for x in pairs],[x[1] for x in pairs])
    sup.apply(list(ms[0].get_atoms()))
    return fs,ms,sup.rms,len(pairs)

def contact_rows(p,ch,iso):
    s=load(p); model=s[0]; lig=ligres(model,ch,'IBP'); lc=coords(lig)
    rows=[]
    for r in model[ch]:
        if r.id[0]!=' ': continue
        rc=np.array([a.coord for a in r if a.element!='H'])
        if len(rc)==0: continue
        d=cdist(lc,rc).min()
        if d<=4.0:
            rows.append({'pdb':p,'chain':ch,'isoform':iso,'pdb_residue':r.id[1],'canonical_residue':r.id[1]-offset.get(p,0),'resname':r.resname,'min_distance_A':d})
    return rows

def sasa(p,ch):
    s=load(p); model=s[0]
    # retain one protein chain, heme cofactor, and ibuprofen; remove other chains/hetero/waters.
    for c in list(model):
        if c.id!=ch: model.detach_child(c.id)
    c=model[ch]
    for r in list(c):
        if r.id[0]!=' ' and r.resname not in ('HEM','IBP'): c.detach_child(r.id)
    lig=ligres(model,ch,'IBP')
    apo=copy.deepcopy(model); apo[ch].detach_child(lig.id)
    isolated=copy.deepcopy(lig)
    # build isolated ligand model
    from Bio.PDB import Structure, Model, Chain
    st=Structure.Structure('lig'); mo=Model.Model(0); cn=Chain.Chain('L'); cn.add(isolated); mo.add(cn); st.add(mo)
    sr=ShrakeRupley()
    sr.compute(model,level='A'); complex_sasa=sum(a.sasa for a in model.get_atoms()); lig_complex=sum(a.sasa for a in lig)
    sr.compute(apo,level='A'); apo_sasa=sum(a.sasa for a in apo.get_atoms())
    sr.compute(st,level='A'); lig_free=sum(a.sasa for a in st.get_atoms())
    return {'complex_sasa':complex_sasa,'apo_sasa':apo_sasa,'ligand_free_sasa':lig_free,'ligand_complex_sasa':lig_complex,'buried_total_sasa':apo_sasa+lig_free-complex_sasa,'buried_ligand_sasa':lig_free-lig_complex}

# Complex quality, stereochemistry, contacts, SASA.
rows=[]; contacts=[]; quality=[]
for p,ch,iso in complexes:
    s=load(p); model=s[0]; lig=ligres(model,ch,'IBP'); atoms=heavy(lig)
    m=mol_from_component(cif_ibp,{a.name:a.coord for a in lig})
    Chem.AssignStereochemistryFrom3D(m,replaceExistingTags=True)
    chiral=Chem.FindMolChiralCenters(m)
    pocket=[]
    for r in model[ch]:
        if r.id[0]==' ':
            d=cdist(coords(lig),np.array([a.coord for a in r if a.element!='H'])).min()
            if d<=5: pocket.append(r)
    pocket_b=np.mean([a.bfactor for r in pocket for a in r if a.element!='H'])
    e=meta[p]['entry']; ref=e['refine'][0]
    row={'pdb':p,'chain':ch,'isoform':iso,'resolution_A':e['rcsb_entry_info']['resolution_combined'][0],'Rfree':ref.get('ls_R_factor_R_free'),'ligand_atoms':len(atoms),'ligand_occupancy_mean':np.mean([a.occupancy for a in atoms]),'ligand_B_mean':np.mean([a.bfactor for a in atoms]),'pocket_B_mean':pocket_b,'stereochemistry':','.join(f'{i}{c}' for i,c in chiral),'inchikey':Chem.MolToInchiKey(m)}
    row.update(sasa(p,ch)); rows.append(row)
    contacts += contact_rows(p,ch,iso)
    # key distances use canonical positions
    lc=coords(lig)
    for n in [120,355,385,523,530]:
        k=pdbnum(p,n)
        if k in model[ch]:
            rc=np.array([a.coord for a in model[ch][k] if a.element!='H'])
            quality.append({'pdb':p,'chain':ch,'isoform':iso,'canonical_residue':n,'resname':model[ch][k].resname,'min_distance_A':cdist(lc,rc).min()})
rows=pd.DataFrame(rows); contacts=pd.DataFrame(contacts); quality=pd.DataFrame(quality)
rows.to_csv('/app/analysis/out/structure_complex_quality_sasa.csv',index=False)
contacts.to_csv('/app/analysis/out/structure_ibuprofen_contacts_4A.csv',index=False)
quality.to_csv('/app/analysis/out/structure_key_residue_distances.csv',index=False)
print('COMPLEX QUALITY')
print(rows.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
print('\nKEY DISTANCES')
print(quality.to_string(index=False,float_format=lambda x:f'{x:.3f}'))

# Contact-set concordance using canonical residue numbers.
sets={}
for (p,ch),g in contacts.groupby(['pdb','chain']): sets[(p,ch)]=set(g.canonical_residue)
pair=[]
keys=list(sets)
for i,a in enumerate(keys):
 for b in keys[i+1:]:
  inter=len(sets[a]&sets[b]); union=len(sets[a]|sets[b])
  pair.append({'a':a[0]+a[1],'b':b[0]+b[1],'jaccard':inter/union,'shared':inter,'union':union})
pair=pd.DataFrame(pair)
pair.to_csv('/app/analysis/out/structure_contact_jaccard.csv',index=False)
print('\nCONTACT JACCARD (selected)')
print(pair[(pair.a.isin(['1EQGA','4PH9A'])) | (pair.b.isin(['1EQGA','4PH9A']))].to_string(index=False,float_format=lambda x:f'{x:.3f}'))

# Pose RMSD after active-site alignment to 1EQG chain A.
ref=('1EQG','A'); pose=[]
for p,ch,iso in complexes:
    fs,ms,site_rmsd,npairs=align(ref,(p,ch))
    ref_lig=ligres(fs[0],'A','IBP'); mov_lig=ligres(ms[0],ch,'IBP')
    a={x.name:x.coord for x in heavy(ref_lig)}; b={x.name:x.coord for x in heavy(mov_lig)}
    names=sorted(set(a)&set(b)); xa=np.array([a[n] for n in names]); xb=np.array([b[n] for n in names])
    pose.append({'pdb':p,'chain':ch,'isoform':iso,'active_site_CA_RMSD_A':site_rmsd,'aligned_sites':npairs,'ibuprofen_heavy_atom_RMSD_A':np.sqrt(((xa-xb)**2).sum(axis=1).mean()),'centroid_shift_A':np.linalg.norm(xa.mean(axis=0)-xb.mean(axis=0))})
pose=pd.DataFrame(pose); pose.to_csv('/app/analysis/out/structure_pose_alignment.csv',index=False)
print('\nPOSE ALIGNMENT TO 1EQG A')
print(pose.to_string(index=False,float_format=lambda x:f'{x:.3f}'))

# Substrate-channel overlap. Align arachidonic-acid complex to matching ibuprofen complex.
pt=Chem.GetPeriodicTable(); radii={a.name:pt.GetRvdw(a.element) for a in heavy(ligres(load('1EQG')[0],'A','IBP'))}
overlap=[]; nullrows=[]
for ibp,sub in [(('1EQG','A'),('1DIY','A')),(('4PH9','A'),('3HS5','A'))]:
    fs,ms,site_rmsd,npairs=align(ibp,sub)
    L=ligres(fs[0],ibp[1],'IBP'); A=ligres(ms[0],sub[1],'ACD')
    names=[a.name for a in heavy(L)]; l=np.array([a.coord for a in heavy(L)]); a=np.array([b.coord for b in heavy(A)])
    lr=np.array([radii[n] for n in names]); ar=np.array([pt.GetRvdw(b.element) for b in heavy(A)])
    D=cdist(l,a); clash=(D < (lr[:,None]+ar[None,:]-0.4))
    obs={'ibuprofen_pdb':ibp[0],'substrate_pdb':sub[0],'active_site_CA_RMSD_A':site_rmsd,'min_heavy_atom_distance_A':D.min(),'ibuprofen_atoms_within_2A':int((D.min(axis=1)<2.0).sum()),'ibuprofen_atoms_within_3A':int((D.min(axis=1)<3.0).sum()),'vdw_overlap_atom_pairs':int(clash.sum())}
    # orientation null: random rotations around the ibuprofen centroid, fixed centroid.
    rng=np.random.default_rng(20261215); cent=l.mean(axis=0); n=10000
    rots=Rotation.random(n,random_state=rng).as_matrix()
    vals_min=[]; vals_2=[]; vals_3=[]; vals_clash=[]
    for R in rots:
        x=(l-cent)@R.T+cent; d=cdist(x,a); vals_min.append(d.min()); vals_2.append((d.min(axis=1)<2).sum()); vals_3.append((d.min(axis=1)<3).sum()); vals_clash.append((d < (lr[:,None]+ar[None,:]-0.4)).sum())
    obs.update({'null_rotation_median_min_distance_A':np.median(vals_min),'null_rotation_median_atoms_within_2A':np.median(vals_2),'null_rotation_median_atoms_within_3A':np.median(vals_3),'null_rotation_median_vdw_overlap_pairs':np.median(vals_clash),'percentile_atoms_within_3A':100*(np.array(vals_3)<=obs['ibuprofen_atoms_within_3A']).mean(),'percentile_vdw_overlap_pairs':100*(np.array(vals_clash)<=obs['vdw_overlap_atom_pairs']).mean()})
    overlap.append(obs)
overlap=pd.DataFrame(overlap); overlap.to_csv('/app/analysis/out/structure_substrate_overlap.csv',index=False)
print('\nSUBSTRATE OVERLAP')
print(overlap.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
