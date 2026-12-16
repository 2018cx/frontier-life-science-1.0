from pathlib import Path
from collections import Counter
import gzip
import xml.etree.ElementTree as ET
import gemmi
import numpy as np
from scipy.spatial.distance import cdist
from rdkit import Chem

raw=Path('/app/data/raw')
ccd=gemmi.cif.read_file(str(raw/'CVQ.cif')).sole_block()
desc=ccd.find('_pdbx_chem_comp_descriptor.', ['type','program','descriptor'])
smiles=next(gemmi.cif.as_string(row[2]) for row in desc if row[0]=='SMILES_CANONICAL')
identity=Chem.MolToInchiKey(Chem.MolFromSmiles(smiles))
pubchem=next(iter(Chem.SDMolSupplier(str(raw/'bay.sdf'))))
assert identity==Chem.MolToInchiKey(pubchem)
print('InChIKey match',identity,'heavy atoms',pubchem.GetNumHeavyAtoms())
block=gemmi.cif.read_file(str(raw/'6f7b.cif')).sole_block()
print('refinement',[(k,block.find_value(k)) for k in ('_exptl.method','_refine.ls_d_res_high','_refine.ls_R_factor_R_work','_refine.ls_R_factor_R_free','_struct_ref.pdbx_db_accession','_entity_src_gen.pdbx_gene_src_scientific_name')])
sf=gemmi.cif.read_file(str(raw/'6f7b-sf.cif')).sole_block()
print('reflections',Counter(sf.find_values('_refln.status')), 'amplitudes',sum(x not in ('.','?') for x in sf.find_values('_refln.F_meas_au')))
with gzip.open(raw/'6f7b_validation.xml.gz') as f:
    root=ET.parse(f)
lig_record=next(x for x in root.iter('ModelledSubgroup') if x.get('resname')=='CVQ')
print('validation',{k:lig_record.get(k) for k in ('rscc','rsr','EDIAm','owab','avgoccu','NatomsEDS')})

bound=gemmi.read_structure(str(raw/'6f7b.cif'))[0]['A']
def heavy(res):
    return [a for a in res if not a.element.is_hydrogen and a.altloc in ('\x00','A')]
def xyz(atoms):
    return np.array([list(a.pos) for a in atoms])
def protein(chain):
    return {r.seqid.num:r for r in chain if r.entity_type==gemmi.EntityType.Polymer}
ligres=next(r for r in bound if r.name=='CVQ')
lig=heavy(ligres)
print('coordinate ligand',ligres.seqid, len(lig),'occupancies',sorted({a.occ for a in lig}))
for n,r in protein(bound).items():
    ats=heavy(r); distances=cdist(xyz(lig),xyz(ats)); i,j=np.unravel_index(np.argmin(distances),distances.shape)
    if distances[i,j]<=4:
        print('contact',r.name,n,lig[i].name,ats[j].name,round(distances[i,j],3))
    if 866 <= n <= 872:
        for i,a in enumerate(lig):
            for j,b in enumerate(ats):
                if a.element.name in ('N','O') and b.name in ('N','O') and distances[i,j]<=3.5:
                    print('hinge polar contact',r.name,n,a.name,b.name,round(distances[i,j],3))
for pdb in ['4r8q','4qpm']:
    reference=gemmi.read_structure(str(raw/(pdb+'.cif')))[0]['A']
    refp=protein(reference); bp=protein(bound)
    same=[i for i in sorted(refp.keys() & bp.keys()) if refp[i].name==bp[i].name and len(bp[i]['CA']) and len(refp[i]['CA'])]
    # Fit matching C-alpha atoms and discard large conformational shifts once.
    target=xyz([bp[i]['CA'][0] for i in same]); source=xyz([refp[i]['CA'][0] for i in same]); keep=np.ones(len(same),bool)
    for k in range(2):
        center_s=source[keep].mean(0); center_t=target[keep].mean(0)
        u,_,v=np.linalg.svd((source[keep]-center_s).T@(target[keep]-center_t))
        sign=np.diag([1,1,np.linalg.det(u@v)]); rotation=u@sign@v
        transform=lambda pos:(pos-center_s)@rotation+center_t
        deviations=np.linalg.norm(transform(source)-target,axis=1)
        if k==0: keep=deviations<2.0
    adp=heavy(next(r for r in reference if r.name=='ADP'))
    dist=cdist(xyz(lig),transform(xyz(adp)))
    i,j=np.unravel_index(np.argmin(dist),dist.shape)
    adenine=[j for j,a in enumerate(adp) if not any(x in a.name for x in ["'",'P']) and a.name not in ('O1A','O2A','O3A','O1B','O2B','O3B')]
    print(pdb,'aligned',keep.sum(),'of',len(keep),'CA RMSD',round(np.sqrt(np.mean(deviations[keep]**2)),3),'overlapping BAY atoms (<2 A)',sum(dist.min(1)<2),'adenine atoms (<2 A)',sum(dist[:,adenine].min(0)<2),'of',len(adenine),'closest',lig[i].name,adp[j].name,round(dist[i,j],3))
    print('adenine overlap',[(adp[j].name,round(dist[:,j].min(),2)) for j in adenine])

for filename in ['PDBe_map.ccp4','ADP_compare.ccp4']:
    m=gemmi.read_ccp4_map(str(raw/filename),setup=True)
    grid=np.array(m.grid,copy=False); mean=grid.mean(); sigma=grid.std()
    z=np.array([(m.grid.interpolate_value(a.pos)-mean)/sigma for a in lig])
    print(filename,'density at ligand atoms in grid SD units',np.round(np.quantile(z,[0,.25,.5,.75,1]),2),'above 1 sigma',sum(z>1))
