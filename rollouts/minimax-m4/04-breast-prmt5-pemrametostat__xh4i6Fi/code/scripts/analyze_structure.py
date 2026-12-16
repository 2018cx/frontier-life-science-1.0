#!/usr/bin/env python3
"""Coordinate-level analysis of pemrametostat bound to human PRMT5."""
import copy, csv, hashlib, json, math, os
import gemmi
import numpy as np
from rdkit import Chem
from rdkit.Chem import inchi, rdMolDescriptors
from Bio.PDB import MMCIFParser, SASA

ROOT = '/app'
DATA = f'{ROOT}/data/structure'
OUT = f'{ROOT}/analysis/results'
os.makedirs(OUT, exist_ok=True)

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as fh:
        for chunk in iter(lambda: fh.read(1<<20), b''): h.update(chunk)
    return h.hexdigest()

def pdb_ligand_mol(cif_path, comp_id='A1BLM', chain_name='A', seqid='701'):
    block=gemmi.cif.read(cif_path)[0]
    atom_rows=[r for r in block.find('_chem_comp_atom.',['comp_id','atom_id','type_symbol']) if r[0]==comp_id]
    bond_rows=[r for r in block.find('_chem_comp_bond.',['comp_id','atom_id_1','atom_id_2','value_order']) if r[0]==comp_id]
    rw=Chem.RWMol(); idx={}
    for r in atom_rows: idx[r[1]]=rw.AddAtom(Chem.Atom(r[2]))
    order={'sing':Chem.BondType.SINGLE,'doub':Chem.BondType.DOUBLE,'trip':Chem.BondType.TRIPLE}
    for r in bond_rows: rw.AddBond(idx[r[1]],idx[r[2]],order[r[3]])
    mol=rw.GetMol()
    st=gemmi.read_structure(cif_path)
    lig=st[0][chain_name][seqid][0]
    by_name={a.name:a for a in lig}
    conf=Chem.Conformer(mol.GetNumAtoms())
    for r in atom_rows:
        p=by_name[r[1]].pos
        conf.SetAtomPosition(idx[r[1]],(p.x,p.y,p.z))
    mol.AddConformer(conf)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    return mol

def angle_at_h(donor,h,acceptor):
    v1=donor-h; v2=acceptor-h
    c=(v1.x*v2.x+v1.y*v2.y+v1.z*v2.z)/(v1.length()*v2.length())
    return math.degrees(math.acos(max(-1,min(1,c))))

def transform_pos(transform,pos):
    v=transform.apply(pos)
    return gemmi.Position(v.x,v.y,v.z)

def ca_map(st,chain='A'):
    return {int(str(r.seqid)):r['CA'][0].pos for r in st[0][chain]
            if r.entity_type==gemmi.EntityType.Polymer and 'CA' in r}

def overlap_with_peptide(st_ref, st_mov, ligand_resname, ligand_chain='A'):
    fixed=ca_map(st_ref); mov=ca_map(st_mov)
    keys=sorted(set(fixed)&set(mov))
    sup=gemmi.superpose_positions([fixed[k] for k in keys],[mov[k] for k in keys])
    lig=next(r for ch in st_mov[0] for r in ch if r.name==ligand_resname)
    lig_pos=[transform_pos(sup.transform,a.pos) for a in lig if a.element.name!='H']
    rows=[]
    for chain in st_ref[0]:
        for res in chain:
            if res.entity_type!=gemmi.EntityType.Polymer: continue
            # only short peptide chains, not PRMT5/MEP50
            if chain.name in ('A','B'): continue
            for a in res:
                if a.element.name=='H': continue
                for p in lig_pos:
                    rows.append((p.dist(a.pos),chain.name,res.name,str(res.seqid),a.name))
    rows.sort()
    return {
        'n_ca':len(keys),'ca_rmsd_A':sup.rmsd,
        'min_ligand_peptide_distance_A':rows[0][0],
        'closest_peptide_atom':rows[0][1:],
        'ligand_peptide_atom_pairs_lt_2A':sum(x[0]<2.0 for x in rows),
        'ligand_peptide_atom_pairs_lt_3A':sum(x[0]<3.0 for x in rows),
        'n_ligand_peptide_atom_pairs':len(rows),
    }

# ---------- identity ----------
pdb_mol=pdb_ligand_mol(f'{DATA}/9MGL.cif')
pubchem_mol=Chem.MolFromMolFile(f'{ROOT}/data/drug/pemrametostat_90241742_3d.sdf',removeHs=False)
Chem.AssignStereochemistryFrom3D(pubchem_mol)
pdb_key=inchi.InchiToInchiKey(inchi.MolToInchi(pdb_mol))
pubchem_key=inchi.InchiToInchiKey(inchi.MolToInchi(pubchem_mol))

# ---------- structure and protein identity ----------
st=gemmi.read_structure(f'{DATA}/9MGL.cif'); model=st[0]
lig=model['A']['701'][0]; mta=model['A']['702'][0]
uniprot=json.load(open(f'{DATA}/uniprot_O14744.json'))
upseq=uniprot['sequence']['value']
prmt5=[r for r in model['A'] if r.entity_type==gemmi.EntityType.Polymer]
modelseq=''.join(gemmi.one_letter_code([r.name for r in prmt5]))
start=int(str(prmt5[0].seqid)); end=int(str(prmt5[-1].seqid))
mep50_uniprot=json.load(open(f'{DATA}/uniprot_Q9BQA1.json'))['sequence']['value']
mep50=[r for r in model['B'] if r.entity_type==gemmi.EntityType.Polymer]
mep50_mismatches=[]
for r in mep50:
    pos=int(str(r.seqid)); aa=gemmi.one_letter_code([r.name])
    if mep50_uniprot[pos-1] != aa: mep50_mismatches.append((pos,aa,mep50_uniprot[pos-1]))
features=[]
for f in uniprot.get('features',[]):
    if f['type'] in ('Active site','Binding site','Site'):
        features.append({'type':f['type'],'start':f['location']['start']['value'],
                         'end':f['location']['end']['value'],'description':f.get('description','')})

# ---------- contacts ----------
lig_heavy=[a for a in lig if a.element.name!='H']
contact_pairs=[]; per_res={}
for chain in model:
    for res in chain:
        if res.entity_type!=gemmi.EntityType.Polymer: continue
        for a in res:
            if a.element.name=='H': continue
            for la in lig_heavy:
                d=la.pos.dist(a.pos)
                if d<=4.0:
                    row={'distance_A':d,'chain':chain.name,'resname':res.name,'resid':int(str(res.seqid)),
                         'protein_atom':a.name,'ligand_atom':la.name,
                         'protein_element':a.element.name,'ligand_element':la.element.name}
                    contact_pairs.append(row)
                    key=(chain.name,res.name,int(str(res.seqid)))
                    per_res.setdefault(key,[]).append(row)
contact_pairs.sort(key=lambda x:x['distance_A'])
residue_contacts=[]
for key,rows in per_res.items():
    best=min(rows,key=lambda x:x['distance_A'])
    residue_contacts.append({'chain':key[0],'resname':key[1],'resid':key[2],
                             'min_distance_A':best['distance_A'],'protein_atom':best['protein_atom'],
                             'ligand_atom':best['ligand_atom'],'n_atom_pairs_le_4A':len(rows)})
residue_contacts.sort(key=lambda x:x['min_distance_A'])

# H-bond geometry using deposited hydrogens
def attached_h(atom,atoms):
    return [x for x in atoms if x.element.name=='H' and x.pos.dist(atom.pos)<1.25]
hbonds=[]
for chain in model:
    for res in chain:
        if res.entity_type!=gemmi.EntityType.Polymer: continue
        for pa in res:
            if pa.element.name not in ('N','O','S'): continue
            for la in lig:
                if la.element.name not in ('N','O','S'): continue
                d=pa.pos.dist(la.pos)
                if d>3.6: continue
                candidates=[]
                for h in attached_h(pa,list(res)):
                    candidates.append(('protein_donor',h.name,angle_at_h(pa.pos,h.pos,la.pos)))
                for h in attached_h(la,list(lig)):
                    candidates.append(('ligand_donor',h.name,angle_at_h(la.pos,h.pos,pa.pos)))
                for donor,hname,ang in candidates:
                    if ang>=120:
                        hbonds.append({'distance_A':d,'chain':chain.name,'resname':res.name,
                                       'resid':int(str(res.seqid)),'protein_atom':pa.name,
                                       'ligand_atom':la.name,'donor':donor,'hydrogen':hname,
                                       'angle_D_H_A_deg':ang})

# annotated catalytic/binding residue distances
annotated=[]
for f in features:
    for resid in range(f['start'],f['end']+1):
        try:
            res=model['A'][str(resid)][0]
        except (KeyError, IndexError):
            continue
        ds=[a.pos.dist(la.pos) for a in res if a.element.name!='H' for la in lig_heavy]
        annotated.append({'feature_type':f['type'],'description':f['description'],'resid':resid,
                          'resname':res.name,'min_ligand_distance_A':min(ds) if ds else None})

# ligand--MTA geometry
lm=[]
for a in lig_heavy:
    for b in mta:
        if b.element.name=='H': continue
        lm.append((a.pos.dist(b.pos),a.name,b.name))
lm.sort()

# ---------- SASA burial (heavy atoms only) ----------
parser=MMCIFParser(QUIET=True)
bio=parser.get_structure('9MGL',f'{DATA}/9MGL.cif')
for chain in bio[0]:
    for res in list(chain):
        if res.id[0]!=' ' and res.resname not in ('A1BLM','MTA'):
            chain.detach_child(res.id)
        else:
            for a in list(res):
                if a.element=='H': res.detach_child(a.id)
SASA.ShrakeRupley().compute(bio,level='A')
lig_bio=next(r for r in bio.get_residues() if r.resname=='A1BLM')
sasa_complex=sum(a.sasa for a in lig_bio.get_atoms())
lig_free=copy.deepcopy(lig_bio)
SASA.ShrakeRupley().compute(lig_free,level='A')
sasa_free=sum(a.sasa for a in lig_free.get_atoms())

# ---------- B factors ----------
lig_b=[a.b_iso for a in lig_heavy]
prot_b=[a.b_iso for r in prmt5 for a in r if a.element.name!='H']
pocket_atoms=[]
for chain in model:
    for res in chain:
        if res.entity_type!=gemmi.EntityType.Polymer: continue
        for a in res:
            if a.element.name=='H': continue
            if min(a.pos.dist(la.pos) for la in lig_heavy)<=4.0: pocket_atoms.append(a)

# ---------- map support ----------
doc=gemmi.cif.read(f'{DATA}/9MGL-sf.cif'); rb=gemmi.as_refln_blocks(doc)[0]
mtz=gemmi.CifToMtz().convert_block_to_mtz(rb)
obs=mtz.transform_f_phi_to_map('FWT','PHWT',sample_rate=3.0)
dc=gemmi.DensityCalculatorX(); dc.d_min=2.25; dc.rate=1.5
dc.set_grid_cell_and_spacegroup(st); dc.initialize_grid(); dc.add_model_density_to_grid(st[0]); calc=dc.grid
uc=obs.unit_cell; nu,nv,nw=obs.nu,obs.nv,obs.nw
atoms=[]
for a in lig_heavy:
    f=uc.fractionalize(a.pos); atoms.append([f.x%1,f.y%1,f.z%1])
atoms=np.array(atoms)
def local_rscc(radius):
    idx=set()
    for f in atoms:
        for iu in range(int(np.floor((f[0]-radius/uc.a)*nu)),int(np.ceil((f[0]+radius/uc.a)*nu))+1):
            for iv in range(int(np.floor((f[1]-radius/uc.b)*nv)),int(np.ceil((f[1]+radius/uc.b)*nv))+1):
                for iw in range(int(np.floor((f[2]-radius/uc.c)*nw)),int(np.ceil((f[2]+radius/uc.c)*nw))+1):
                    idx.add((iu%nu,iv%nv,iw%nw))
    idx=np.array(sorted(idx))
    xyz=np.column_stack([idx[:,0]/nu*uc.a,idx[:,1]/nv*uc.b,idx[:,2]/nw*uc.c])
    dmin=np.full(len(idx),np.inf); cell=np.array([uc.a,uc.b,uc.c])
    for f in atoms:
        d=xyz-f*cell; d-=np.round(d/cell)*cell
        dmin=np.minimum(dmin,np.sqrt((d**2).sum(1)))
    ii=idx[dmin<=radius]
    o=obs.array[ii[:,0],ii[:,1],ii[:,2]]; c=calc.array[ii[:,0],ii[:,1],ii[:,2]]
    return {'radius_A':radius,'n_grid_points':int(len(ii)),'rscc':float(np.corrcoef(o,c)[0,1])}
rscc=[local_rscc(r) for r in (1.5,2.0,2.5)]
import xml.etree.ElementTree as ET
valroot=ET.parse(f'{DATA}/9mgl_validation.xml').getroot()
validation_ligand=None
for e in valroot.iter('ModelledSubgroup'):
    if e.attrib.get('resname')=='A1BLM': validation_ligand=e.attrib
entry=valroot.find('Entry').attrib
cifblock=gemmi.cif.read(f'{DATA}/9MGL.cif')[0]
completeness=float(cifblock.find_value('_reflns.percent_possible_obs'))
n_obs=int(cifblock.find_value('_reflns.number_obs'))
redundancy=float(cifblock.find_value('_reflns.pdbx_redundancy'))

# ---------- substrate overlap and controls ----------
st5=gemmi.read_structure(f'{DATA}/5FA5.cif'); st4=gemmi.read_structure(f'{DATA}/4GQB.cif')
overlap5=overlap_with_peptide(st5,st,'A1BLM')
overlap4=overlap_with_peptide(st4,st,'A1BLM')
# MTA superposition positive control for 5FA5
fixed=ca_map(st5); mov=ca_map(st); keys=sorted(set(fixed)&set(mov))
sup=gemmi.superpose_positions([fixed[k] for k in keys],[mov[k] for k in keys])
m9=st[0]['A']['702'][0]; m5=st5[0]['A']['701'][0]; m5map={a.name:a for a in m5}
mta_pairs=[(transform_pos(sup.transform,a.pos),m5map[a.name].pos) for a in m9 if a.name in m5map]
mta_rmsd=float(np.sqrt(np.mean([p.dist(q)**2 for p,q in mta_pairs])))
controls=[]
for pid,ligname in [('6UXX','QL1'),('6UXY','QKY')]:
    other=gemmi.read_structure(f'{DATA}/{pid}.cif')
    controls.append({'pdb_id':pid,'ligand':ligname,**overlap_with_peptide(st5,other,ligname)})

summary={
 'files':{p:sha256(f'{DATA}/{p}') for p in ['9MGL.cif','9MGL-sf.cif','5FA5.cif','4GQB.cif','6UXX.cif','6UXY.cif','9mgl_validation.xml','uniprot_O14744.json','uniprot_Q9BQA1.json']},
 'pdb_id':'9MGL','method':'X-ray diffraction','resolution_A':2.25,
 'refinement_R':float(entry['PDB-R']),'refinement_Rfree':float(entry['PDB-Rfree']),
 'data_completeness_percent':completeness,'unique_observed_reflections':n_obs,'redundancy':redundancy,
 'protein_identity':{'uniprot':'O14744','modeled_residues':[start,end],'modeled_length':len(modelseq),
                     'exact_sequence_match':modelseq==upseq[start-1:end],
                     'mep50_uniprot':'Q9BQA1','mep50_modeled_residues':[int(str(mep50[0].seqid)),int(str(mep50[-1].seqid))],
                     'mep50_modeled_length':len(mep50),'mep50_positionwise_mismatches':len(mep50_mismatches)},
 'ligand_identity':{
   'pdb_component':'A1BLM','pdb_formula':rdMolDescriptors.CalcMolFormula(pdb_mol),
   'pubchem_formula':rdMolDescriptors.CalcMolFormula(pubchem_mol),
   'pdb_inchikey':pdb_key,'pubchem_inchikey':pubchem_key,'inchikey_match':pdb_key==pubchem_key,
   'pdb_chiral_centers':[(a.GetSymbol(),a.GetProp('_CIPCode')) for a in pdb_mol.GetAtoms() if a.HasProp('_CIPCode')],
   'pubchem_chiral_centers':[(a.GetSymbol(),a.GetProp('_CIPCode')) for a in pubchem_mol.GetAtoms() if a.HasProp('_CIPCode')],
   'n_atoms':len(lig),'n_heavy_atoms':len(lig_heavy)},
 'binding':{
   'ligand_chain':'A','ligand_resid':701,'all_ligand_occupancy':sorted(set(a.occ for a in lig)),
   'protein_chains_contacted':sorted(set(x['chain'] for x in residue_contacts)),
   'n_contact_residues_le_4A':len(residue_contacts),'n_contact_atom_pairs_le_4A':len(contact_pairs),
   'closest_contact_A':contact_pairs[0]['distance_A'],
   'hbonds_ge_120deg':hbonds,'min_ligand_MTA_distance_A':lm[0][0],
   'closest_ligand_MTA_atoms':lm[0][1:],
   'sasa_heavy_atom_A2':{'complex_with_PRMT5_MEP50_MTA':sasa_complex,'free_ligand':sasa_free,
                         'buried_fraction':1-sasa_complex/sasa_free},
   'b_factor_A2':{'ligand_heavy_mean':float(np.mean(lig_b)),'ligand_heavy_median':float(np.median(lig_b)),
                  'PRMT5_heavy_mean':float(np.mean(prot_b)),'pocket_heavy_mean':float(np.mean([a.b_iso for a in pocket_atoms]))},
   'density':{'recomputed_local_rscc':rscc,'wwPDB_validation_ligand':validation_ligand}},
 'uniprot_annotated_site_distances':annotated,
 'substrate_overlap':{
   '5FA5':overlap5,'4GQB':overlap4,
   '5FA5_MTA_positive_control':{'n_common_MTA_atoms':len(mta_pairs),'rmsd_A':mta_rmsd}},
 'spatial_negative_controls_vs_5FA5_H4_Arg3':controls,
}
with open(f'{OUT}/structure_summary.json','w') as fh: json.dump(summary,fh,indent=2)
with open(f'{OUT}/structure_contacts.csv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=list(contact_pairs[0].keys())); w.writeheader(); w.writerows(contact_pairs)
with open(f'{OUT}/structure_residue_contacts.csv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=list(residue_contacts[0].keys())); w.writeheader(); w.writerows(residue_contacts)
with open(f'{OUT}/structure_hbonds.csv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=list(hbonds[0].keys())); w.writeheader(); w.writerows(hbonds)

print(json.dumps({
 'resolution_A':summary['resolution_A'],'R':summary['refinement_R'],'Rfree':summary['refinement_Rfree'],
 'sequence_match':summary['protein_identity']['exact_sequence_match'],
 'ligand_formula':summary['ligand_identity']['pdb_formula'],
 'pdb_inchikey':pdb_key,'pubchem_inchikey':pubchem_key,'inchikey_match':pdb_key==pubchem_key,
 'contact_residues':len(residue_contacts),'closest_contact_A':contact_pairs[0]['distance_A'],
 'hbonds':[(x['resname'],x['resid'],x['protein_atom'],x['ligand_atom'],round(x['distance_A'],3),round(x['angle_D_H_A_deg'],1)) for x in hbonds],
 'buried_fraction':summary['binding']['sasa_heavy_atom_A2']['buried_fraction'],
 'local_rscc_2A':next(x['rscc'] for x in rscc if x['radius_A']==2.0),
 'validation_rscc':float(validation_ligand['rscc']),
 'overlap_5FA5':overlap5,'overlap_4GQB':overlap4,'MTA_rmsd_5FA5':mta_rmsd,
 'negative_controls':controls},indent=2))
