import json,math,re,gzip,shutil,os
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np,pandas as pd
import gemmi
from rdkit import Chem
from rdkit.Chem import inchi

base=Path('/app/analysis/data/structures')

# Chemical identity: PDB chemical component versus PubChem record.
ccd=gemmi.cif.read(str(base/'032.cif')).sole_block()
def ccd_value(tag):return gemmi.cif.as_string(ccd.find_value(tag))
ccd_formula=ccd_value('_chem_comp.formula').replace(' ','')
# Descriptor loop contains multiple rows; extract InChI and InChIKey explicitly.
desc={}
loop=ccd.find_loop('_pdbx_chem_comp_descriptor.type').get_loop()
for i in range(loop.length()):
    typ=gemmi.cif.as_string(loop[i,1]);prog=gemmi.cif.as_string(loop[i,2]);val=gemmi.cif.as_string(loop[i,4])
    if typ=='InChI':desc['InChI']=val
    if typ=='InChIKey':desc['InChIKey']=val
    if typ=='SMILES_CANONICAL' and prog=='OpenEye OEToolkits':desc['SMILES']=val
pub=json.load(open(base/'vemurafenib_pubchem_properties.json'))['PropertyTable']['Properties'][0]
pub_mol=Chem.MolFromMolFile(str(base/'vemurafenib_pubchem_2d.sdf'))
ccd_mol=Chem.MolFromSmiles(desc['SMILES'])
identity={
 'ccd_formula':ccd_formula,'pubchem_formula':pub['MolecularFormula'],
 'ccd_InChIKey':desc['InChIKey'],'pubchem_InChIKey':pub['InChIKey'],
 'ccd_RDKit_InChIKey':inchi.MolToInchiKey(ccd_mol),'pubchem_RDKit_InChIKey':inchi.MolToInchiKey(pub_mol),
 'ccd_canonical_SMILES':Chem.MolToSmiles(ccd_mol,canonical=True),'pubchem_canonical_SMILES':Chem.MolToSmiles(pub_mol,canonical=True),
 'ccd_name':ccd_value('_chem_comp.name'),'pubchem_IUPACName':pub['IUPACName'],
 'ccd_synonyms':ccd_value('_chem_comp.pdbx_synonyms')}
identity['formula_match']=identity['ccd_formula']==identity['pubchem_formula']
identity['InChIKey_match']=identity['ccd_InChIKey']==identity['pubchem_InChIKey']
identity['RDKit_InChIKey_match']=identity['ccd_RDKit_InChIKey']==identity['pubchem_RDKit_InChIKey']
json.dump(identity,open('/app/analysis/outputs/vemurafenib_chemical_identity.json','w'),indent=1)
print('CHEMICAL IDENTITY',json.dumps(identity,indent=1))

# Structure helpers.
def load(pdb):
    st=gemmi.read_structure(str(base/f'{pdb}.cif'))
    return st

def ligand_residues(st):
    return [(ch.name,r) for ch in st[0] for r in ch if r.name=='032']

def ligand_role(atom):
    if atom.name in ('N14','N27'): return 'donor'
    if atom.name in ('N03','O19','O29','O30'): return 'acceptor'
    return None

def protein_role(atom,residue):
    if atom.name=='N' and residue.name!='PRO': return 'donor'
    if atom.name in ('O','OXT'): return 'acceptor'
    if atom.name in ('NZ','NE','NH1','NH2','ND1','ND2','NE1','NE2'): return 'donor'
    if atom.name in ('OD1','OD2','OE1','OE2','OG','OG1','OH'): return 'both'
    return None

def contacts(st,chain_name,lig):
    rows=[];polar=[]
    for ch in st[0]:
        for r in ch:
            if r.entity_type!=gemmi.EntityType.Polymer:continue
            best=None
            for pa in r:
                if pa.element.name=='H':continue
                for la in lig:
                    if la.element.name=='H':continue
                    d=pa.pos.dist(la.pos)
                    if best is None or d<best[0]:best=(d,pa,la)
                    if d<=3.5:
                        pr=protein_role(pa,r);lr=ligand_role(la)
                        compatible=(pr=='donor' and lr=='acceptor') or (pr=='acceptor' and lr=='donor') or (pr=='both' and lr in ('donor','acceptor'))
                        if compatible:
                            polar.append({'protein_chain':ch.name,'residue':r.name,'seqid':r.seqid.num,'protein_atom':pa.name,
                                          'protein_role':pr,'ligand_atom':la.name,'ligand_role':lr,'distance_A':d})
            if best and best[0]<=4.0:
                rows.append({'protein_chain':ch.name,'residue':r.name,'seqid':r.seqid.num,'min_distance_A':best[0],
                             'protein_atom':best[1].name,'ligand_atom':best[2].name})
    return pd.DataFrame(rows).sort_values('min_distance_A'),pd.DataFrame(polar).sort_values('distance_A')

def bfactor_stats(st,chain_name,lig):
    lig_b=[a.b_iso for a in lig if a.element.name!='H']
    prot_b=[a.b_iso for ch in st[0] for r in ch if r.entity_type==gemmi.EntityType.Polymer for a in r if a.element.name!='H']
    return np.mean(lig_b),np.median(lig_b),np.mean(prot_b),np.median(prot_b)

def omit_map(pdb,st):
    sf=base/f'{pdb}-sf.cif'
    if not sf.exists():
        with gzip.open(str(sf)+'.gz','rb') as i,open(sf,'wb') as o:shutil.copyfileobj(i,o)
    # Zero ligand occupancy to omit it from model phases.
    s=st.clone();ligs=ligand_residues(s)
    for _,r in ligs:
        for a in r:a.occ=0.0
    dc=gemmi.DensityCalculatorX();dc.d_min=s.resolution;dc.rate=1.5;dc.set_grid_cell_and_spacegroup(s)
    dc.put_model_density_on_grid(s[0]);fg=gemmi.transform_map_to_f_phi(dc.grid)
    doc=gemmi.cif.read(str(sf));rb=list(gemmi.as_refln_blocks(doc))[0]
    mtz=gemmi.CifToMtz().convert_block_to_mtz(rb);arr=mtz.array
    fo=arr[:,mtz.column_with_label('FP').idx].astype(float)
    fc=np.array([fg.get_value(int(h),int(k),int(l)) for h,k,l in arr[:,:3]])
    finite=np.isfinite(fo)
    amp=np.abs(fc);scale=(fo[finite]*amp[finite]).sum()/(amp[finite]**2).sum();fc=fc*scale
    coef=fo*np.exp(1j*np.angle(fc))-fc
    coef[~finite]=0
    fcol=mtz.add_column('FOMIT','F');pcol=mtz.add_column('PHIOMIT','P')
    fcol.array[:]=np.abs(coef);pcol.array[:]=np.degrees(np.angle(coef))
    mp=mtz.transform_f_phi_to_map('FOMIT','PHIOMIT',sample_rate=1.5);mp.normalize()
    allv=np.asarray(mp.array).ravel()
    out=[]
    for chain_name,lig in ligand_residues(st):
        vals=np.array([mp.interpolate_value(a.pos) for a in lig if a.element.name!='H'])
        prot=np.array([mp.interpolate_value(a.pos) for ch in st[0] if ch.name==chain_name for r in ch if r.entity_type==gemmi.EntityType.Polymer for a in r if a.element.name!='H'])
        out.append({'pdb':pdb,'ligand_chain':chain_name,'ligand_atoms':len(vals),'omit_FoFc_mean_sigma':vals.mean(),
                    'omit_FoFc_median_sigma':np.median(vals),'omit_FoFc_min_sigma':vals.min(),
                    'fraction_atoms_gt_2sigma':np.mean(vals>2),'fraction_atoms_gt_3sigma':np.mean(vals>3),
                    'protein_atom_mean_sigma':prot.mean(),'protein_atom_median_sigma':np.median(prot),
                    'mean_ligand_density_percentile_in_cell':np.mean(allv<vals.mean())})
    return out,float(scale),float(np.corrcoef(fo[finite],amp[finite])[0,1])

def validation(pdb):
    root=ET.parse(base/f'{pdb.lower()}_validation.xml').getroot();rows=[]
    for e in root.iter('ModelledSubgroup'):
        if e.attrib.get('resname')=='032':rows.append(dict(e.attrib))
    entry=root.find('Entry').attrib
    return rows,entry

summary=[];omit=[];validation_rows=[];contact_tables={};polar_tables={}
for pdb in ['3OG7','4RZV']:
    st=load(pdb);doc=gemmi.cif.read(str(base/f'{pdb}.cif'));b=doc.sole_block()
    ligs=ligand_residues(st)
    print('\nSTRUCTURE',pdb,'resolution',st.resolution,'ligands',[(c,r.seqid.num,len(r)) for c,r in ligs])
    for chain_name,lig in ligs:
        c,p=contacts(st,chain_name,lig);contact_tables[f'{pdb}_{chain_name}']=c;polar_tables[f'{pdb}_{chain_name}']=p
        lb,lbmed,pb,pbmed=bfactor_stats(st,chain_name,lig)
        res600=[]
        for r in st[0][chain_name]:
            if r.entity_type==gemmi.EntityType.Polymer and r.seqid.num==600:res600.append(f'{chain_name}:{r.name}')
        summary.append({'pdb':pdb,'ligand_chain':chain_name,'resolution_A':st.resolution,
                        'R_work':float(b.find_value('_refine.ls_R_factor_R_work')),'R_free':float(b.find_value('_refine.ls_R_factor_R_free')),
                        'ligand_atoms':len([a for a in lig if a.element.name!='H']),'ligand_mean_B':lb,'ligand_median_B':lbmed,
                        'protein_mean_B':pb,'protein_median_B':pbmed,'residue_600_observed':';'.join(res600),
                        'contacts_within_4A':len(c),'donor_acceptor_contacts_within_3p5A':len(p)})
        print(' ligand chain',chain_name,'B',lb,lbmed,'protein B',pb,pbmed,'res600_same_chain',res600,'contacts',len(c),'donor/acceptor',len(p))
        print(c.head(25).to_string(index=False));print('POLAR');print(p.to_string(index=False))
    om,scale,corr=omit_map(pdb,st);omit+=om
    print('omit map scale/corr',scale,corr);print(pd.DataFrame(om).to_string(index=False))
    vr,entry=validation(pdb);validation_rows+=vr
    print('validation ligands',vr)

pd.DataFrame(summary).to_csv('/app/analysis/outputs/structure_summary.tsv',sep='\t',index=False)
pd.DataFrame(omit).to_csv('/app/analysis/outputs/ligand_omit_map_support.tsv',sep='\t',index=False)
pd.DataFrame(validation_rows).to_csv('/app/analysis/outputs/ligand_validation_metrics.tsv',sep='\t',index=False)
for k,v in contact_tables.items():v.to_csv(f'/app/analysis/outputs/{k}_ligand_contacts.tsv',sep='\t',index=False)
for k,v in polar_tables.items():v.to_csv(f'/app/analysis/outputs/{k}_ligand_polar_contacts.tsv',sep='\t',index=False)

# Compare binding pose in the V600E construct (3OG7) and non-V600E R509H construct (4RZV).
st3=load('3OG7');st4=load('4RZV')
def ca_map(st,chain):
    return {r.seqid.num:a.pos for r in st[0][chain] if r.entity_type==gemmi.EntityType.Polymer for a in r if a.name=='CA'}
def pose_rmsd(chain4):
    m3=ca_map(st3,'A');m4=ca_map(st4,chain4);common=sorted(set(m3)&set(m4))
    target=[m3[i] for i in common];mobile=[m4[i] for i in common]
    sup=gemmi.superpose_positions(target,mobile)
    l3=st3[0]['A'].get_ligands()[0];l4=[r for c,r in ligand_residues(st4) if c==chain4][0]
    a3={a.name:a.pos for a in l3};a4={a.name:a.pos for a in l4};atoms=sorted(set(a3)&set(a4))
    moved=[]
    for n in atoms:
        p=gemmi.Position(a4[n]);p=sup.transform.apply(p);moved.append(p)
    def xyz(p): return (p.x,p.y,p.z)
    d=np.array([math.sqrt(sum((a-b)**2 for a,b in zip(xyz(moved[i]),xyz(a3[n])))) for i,n in enumerate(atoms)])
    return len(common),sup.rmsd,len(atoms),float(np.sqrt(np.mean(d**2))),float(np.max(d))
rows=[]
for c in ['A','B']:
    n,ca,na,lr,maxd=pose_rmsd(c);rows.append({'comparison':'3OG7_A_vs_4RZV_'+c,'common_CA':n,'CA_RMSD_A':ca,'ligand_atoms':na,'ligand_RMSD_A':lr,'ligand_max_atom_deviation_A':maxd})
pd.DataFrame(rows).to_csv('/app/analysis/outputs/3OG7_vs_4RZV_pose_comparison.tsv',sep='\t',index=False)
print('\nPOSE COMPARISON');print(pd.DataFrame(rows).to_string(index=False))
