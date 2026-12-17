from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
from collections import defaultdict
import numpy as np, json
p=MMCIF2Dict('/app/analysis/9MGL.cif')
# Take non-hydrogen atoms of ligand and human PRMT5 (label asym A / entity 1).
cols=p['_atom_site.label_atom_id']; comp=p['_atom_site.label_comp_id']; asym=p['_atom_site.label_asym_id']; entity=p['_atom_site.label_entity_id']; elem=p['_atom_site.type_symbol']
xyz=np.c_[[float(x) for x in p['_atom_site.Cartn_x']], [float(x) for x in p['_atom_site.Cartn_y']], [float(x) for x in p['_atom_site.Cartn_z']]]
lig_idx=[i for i,x in enumerate(comp) if x=='A1BLM' and elem[i].upper() not in ['H','D']]
prot_idx=[i for i,x in enumerate(entity) if x=='1' and asym[i]=='A' and elem[i].upper() not in ['H','D']]
mta_idx=[i for i,x in enumerate(comp) if x=='MTA' and elem[i].upper() not in ['H','D']]
D=cdist(xyz[lig_idx],xyz[prot_idx]);
residues=defaultdict(lambda:1e9)
for j,i in enumerate(prot_idx):
 key=(p['_atom_site.auth_seq_id'][i],p['_atom_site.label_comp_id'][i])
 residues[key]=min(residues[key],float(D[:,j].min()))
ligprot=float(D.min());ligmta=float(cdist(xyz[lig_idx],xyz[mta_idx]).min())
contacts=sorted([(dist,num,res) for (num,res),dist in residues.items() if dist<5])
res={
 'entry':'9MGL','resolution_A':2.25,'protein_entity':'human PRMT5 (UniProt O14744, chain A)','ligand_component':'A1BLM (pemrametostat; entity 3, chain C)',
 'ligand_heavy_atom_count':len(lig_idx),'protein_heavy_atom_count':len(prot_idx),
 'min_ligand_PRMT5_heavy_atom_distance_A':ligprot,'min_ligand_MTA_distance_A':ligmta,
 'contact_residue_counts':{f'<{cut}A':sum(v<cut for v in residues.values()) for cut in [3,4,5]},
 'closest_PRMT5_residues_auth_numbering_A':[{ 'residue':f'{r}{n}','min_distance_A':round(d,2)} for d,n,r in contacts[:25]],
 'min_ligand_PRMT5_atom_pair':None
}
# Record ligand and closest protein atom pair.
ij,j=np.unravel_index(np.argmin(D),D.shape); li=lig_idx[ij]; pi=prot_idx[j]
res['min_ligand_PRMT5_atom_pair']={'ligand_atom':cols[li],'protein_atom':cols[pi],'protein_residue':p['_atom_site.label_comp_id'][pi]+p['_atom_site.auth_seq_id'][pi]}
open('/app/analysis/structure_contacts.json','w').write(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))

# Experimental substrate reference: superimpose conserved PRMT5 C-alpha atoms
# between 4GQB (H4 peptide + cofactor analog) and 9MGL.
import gzip, xml.etree.ElementTree as ET
from rdkit import Chem

def atomtable(filename):
    c=MMCIF2Dict(filename); a='_atom_site.'
    names='label_asym_id label_entity_id label_comp_id auth_seq_id label_atom_id type_symbol Cartn_x Cartn_y Cartn_z'.split()
    return [(ch,en,res,num,at,el,np.array([x,y,z],float)) for ch,en,res,num,at,el,x,y,z in zip(*(c[a+n] for n in names))]

def cas(atoms):
    return {(num,res):v for ch,en,res,num,at,el,v in atoms if ch=='A' and en=='1' and at=='CA'}

atoms_ref=atomtable('/app/analysis/data/4gqb'); atoms_main=atomtable('/app/analysis/9MGL.cif')
ref, main=cas(atoms_ref),cas(atoms_main)
match=sorted(ref.keys() & main.keys(),key=lambda k:int(k[0]))
x=np.stack([ref[k] for k in match]); y=np.stack([main[k] for k in match]); xm=x.mean(0); ym=y.mean(0)
u,_,vt=np.linalg.svd((x-xm).T@(y-ym)); s0=np.eye(3);s0[2,2]=np.sign(np.linalg.det(u@vt)); R=u@s0@vt
transform=lambda args:(args-xm)@R+ym
rmsd=np.sqrt(((transform(x)-y)**2).sum(1).mean())
lig=[r for r in atoms_main if r[1]=='3' and r[5]!='H']; lcoords=np.stack([r[-1] for r in lig]);
arg=[r for r in atoms_ref if r[1]=='3' and r[2]=='ARG' and r[3]=='3' and r[4] in ['CB','CG','CD','NE','CZ','NH1','NH2']]
argd=cdist(lcoords,transform(np.stack([r[-1] for r in arg])))
cof=[r for r in atoms_ref if r[1]=='4' and r[5]!='H']; cofd=cdist(lcoords,transform(np.stack([r[-1] for r in cof])))
peptide=[r for r in atoms_ref if r[1]=='3' and r[5]!='H']; pepd=cdist(lcoords,transform(np.stack([r[-1] for r in peptide])))
argmin=np.unravel_index(np.argmin(argd),argd.shape)
val=ET.fromstring(gzip.open('/app/analysis/data/9mgl_valid','rb').read())
vv=next(v for v in val.iter('ModelledSubgroup') if v.get('resname')=='A1BLM')
pub=Chem.SDMolSupplier('/app/analysis/data/pubchem_sdf')[0]
ccd=MMCIF2Dict('/app/analysis/data/pdb_ccd')
key=next(x for x,t in zip(ccd['_pdbx_chem_comp_descriptor.descriptor'],ccd['_pdbx_chem_comp_descriptor.type']) if t=='InChIKey')
assert key==Chem.MolToInchiKey(pub)
res['identity_inchikey_PubChem_SDF_and_PDB_CCD']=key
res['validation']={k:vv.get(k) for k in ['rscc','rsr','EDIAm','avgoccu','owab']}
res['Rwork_Rfree']=[val.find('Entry').get(k) for k in ['PDB-R','PDB-Rfree']]
res['substrate_reference']={'PDB':'4GQB','n_matching_alpha_carbons':len(match),'global_fit_RMSD_A':rmsd,
 'min_distance_to_aligned_H4_Arg3_sidechain_A':float(argd.min()), 'closest_atoms_ligand_H4Arg3':[lig[argmin[0]][4],arg[argmin[1]][4]],
 'min_distance_to_aligned_H4_A':float(pepd.min()),'min_distance_to_aligned_cofactor_analog_A':float(cofd.min()),
 'ligand_heavy_atoms_within_2A_of_aligned_H4':int((pepd.min(axis=1)<2).sum())}

try:
    import gemmi
    rb=gemmi.as_refln_blocks(gemmi.cif.read('/app/analysis/data/9mgl_sf'))[0]
    res['deposited_reflections']=len(rb.make_miller_array())
    def zmap(f,phase):
        m=rb.transform_f_phi_to_map(f,phase,sample_rate=3)
        m.normalize()
        vals=np.array([m.interpolate_value(gemmi.Position(*v)) for v in lcoords])
        return dict(n=len(vals),min=float(vals.min()),median=float(np.median(vals)),max=float(vals.max()),n_above_1sigma=int((vals>1).sum()))
    res['ligand_atom_density_sigma_model_phased']={ '2mFo-DFc':zmap('pdbx_FWT','pdbx_PHWT'), 'mFo-DFc':zmap('pdbx_DELFWT','pdbx_DELPHWT')}
except ImportError:
    pass
open('/app/analysis/structure_contacts.json','w').write(json.dumps(res,indent=2)+'\n')
print(json.dumps({k:res[k] for k in res if k not in ['closest_PRMT5_residues_auth_numbering_A']},indent=2))
