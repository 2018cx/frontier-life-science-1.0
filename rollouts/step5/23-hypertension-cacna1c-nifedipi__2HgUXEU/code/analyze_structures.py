import json, pathlib, math, csv, itertools
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser, NeighborSearch
from Bio.SVDSuperimposer import SVDSuperimposer
from Bio.PDB.SASA import ShrakeRupley
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from rdkit import Chem
from rdkit.Chem import rdFMCS, rdMolDescriptors, Descriptors

ROOT=pathlib.Path('/app/data'); OUT=pathlib.Path('/app/analysis')
pdb_parser=PDBParser(QUIET=True); cif_parser=MMCIFParser(QUIET=True)

def load_structure(pdb):
    path=ROOT/(pdb+'.pdb')
    return pdb_parser.get_structure(pdb,str(path)) if path.exists() else cif_parser.get_structure(pdb,str(ROOT/(pdb+'.cif')))

def fasta(path):
    lines=open(path).read().splitlines(); return ''.join(x.strip() for x in lines if not x.startswith('>'))

def main_chain(structure):
    chains=list(next(structure.get_models()).get_chains())
    return max(chains,key=lambda c:sum(1 for r in c if r.id[0]==' '))

def get_ligand(structure, comp):
    hits=[]
    for model in structure:
        for chain in model:
            for res in chain:
                if res.resname==comp: hits.append(res)
    if not hits: raise ValueError(f'no ligand {comp}')
    return hits[0]

def contacts(ligand, protein_chain, cutoff=4.5):
    ligand_atoms=[a for a in ligand.get_atoms() if a.element!='H']
    protein_atoms=[a for a in protein_chain.get_atoms() if a.element!='H' and a.get_parent().id[0]==' ']
    ns=NeighborSearch(protein_atoms)
    rows=[]
    for la in ligand_atoms:
        for pa in ns.search(la.coord,cutoff,level='A'):
            d=float(np.linalg.norm(la.coord-pa.coord))
            rows.append({'protein_resnum':int(pa.get_parent().id[1]),'protein_resname':pa.get_parent().resname,
                         'protein_atom':pa.name,'ligand_atom':la.name,'distance_A':d,
                         'protein_element':pa.element,'ligand_element':la.element})
    return sorted(rows,key=lambda x:x['distance_A'])

def contact_residues(rows):
    return sorted(set((r['protein_resnum'],r['protein_resname']) for r in rows))

def ligand_sasa(structure, ligand):
    sr=ShrakeRupley(probe_radius=1.4,n_points=200)
    sr.compute(structure,level='A')
    complex_sasa=sum(float(a.sasa) for a in ligand.get_atoms() if a.element!='H')
    # Isolated ligand copy with the same atom coordinates.
    from Bio.PDB.Structure import Structure as StructureClass
    from Bio.PDB.Model import Model as ModelClass
    from Bio.PDB.Chain import Chain as ChainClass
    from Bio.PDB.Residue import Residue as ResidueClass
    from Bio.PDB.Atom import Atom as AtomClass
    iso=StructureClass('isolated'); mod=ModelClass(0); iso.add(mod)
    ch=ChainClass(ligand.get_parent().id); mod.add(ch)
    res=ResidueClass(ligand.id,ligand.resname,' ')
    for a in ligand.get_atoms():
        if a.element=='H': continue
        res.add(AtomClass(a.name,a.coord.copy(),a.bfactor,a.occupancy,a.altloc,a.fullname,a.serial_number,element=a.element))
    ch.add(res); sr.compute(iso,level='A')
    free_sasa=sum(float(a.sasa) for a in res.get_atoms())
    return {'complex_ligand_SASA_A2':complex_sasa,'isolated_ligand_SASA_A2':free_sasa,
            'buried_SASA_A2':free_sasa-complex_sasa,'buried_fraction':(free_sasa-complex_sasa)/free_sasa}

def align_sequences(seq_a,seq_b):
    aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1
    aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
    aln=aligner.align(seq_a,seq_b)[0]
    mapping={}
    for (a0,a1),(b0,b1) in zip(aln.aligned[0],aln.aligned[1]):
        for ai,bi in zip(range(a0,a1),range(b0,b1)):
            if seq_a[ai]==seq_b[bi]: mapping[ai+1]=bi+1
    return aln,mapping

def resnum_set_in_chain(chain):
    return {res.id[1] for res in chain if res.id[0]==' '}

def build_ligand_mol(ligand, ccd):
    rw=Chem.RWMol()
    atoms=[a for a in ligand.get_atoms() if a.element!='H']
    for a in atoms: rw.AddAtom(Chem.Atom(a.element.title()))
    index={a.name:i for i,a in enumerate(atoms)}
    aromatic_atoms=set()
    for b in ccd['chem_comp_bond']:
        a1,a2=b['atom_id_1'],b['atom_id_2']
        if a1 not in index or a2 not in index: continue
        aromatic=b.get('pdbx_aromatic_flag')=='Y'
        order={'sing':Chem.BondType.SINGLE,'doub':Chem.BondType.DOUBLE,'trip':Chem.BondType.TRIPLE}.get(b['value_order'],Chem.BondType.SINGLE)
        if aromatic:
            order=Chem.BondType.AROMATIC; aromatic_atoms.update([a1,a2])
        rw.AddBond(index[a1],index[a2],order)
    mol=rw.GetMol()
    for name in aromatic_atoms:
        if name in index: mol.GetAtomWithIdx(index[name]).SetIsAromatic(True)
    # CCD nitro groups omit formal charges; assign the standard charge-separated form.
    for name,idx in index.items():
        atom=mol.GetAtomWithIdx(idx)
        if atom.GetSymbol()!='N': continue
        oxygen_bonds=[b for b in atom.GetBonds() if b.GetOtherAtom(atom).GetSymbol()=='O']
        if len(oxygen_bonds)==2 and sorted(b.GetBondType() for b in oxygen_bonds)==sorted([Chem.BondType.SINGLE,Chem.BondType.DOUBLE]):
            atom.SetFormalCharge(1)
            for b in oxygen_bonds:
                if b.GetBondType()==Chem.BondType.SINGLE: b.GetOtherAtom(atom).SetFormalCharge(-1)
    Chem.SanitizeMol(mol)
    conf=Chem.Conformer(len(atoms))
    for i,a in enumerate(atoms): conf.SetAtomPosition(i,tuple(float(x) for x in a.coord))
    mol.AddConformer(conf)
    return mol

def mapped_residue_map(seq_from,seq_to):
    aln,mapping=align_sequences(seq_from,seq_to)
    return aln,mapping

seq_rabbit=fasta(ROOT/'P07293.fasta'); seq_human=fasta(ROOT/'Q13936.fasta')
seq_human11=fasta(ROOT/'Q13698.fasta'); seq_human13=fasta(ROOT/'Q01668.fasta')
aln12,map12=align_sequences(seq_rabbit,seq_human)
aln11,map11=align_sequences(seq_rabbit,seq_human11)
aln13,map13=align_sequences(seq_rabbit,seq_human13)
print('SEQUENCE_IDENTITY',json.dumps({
 'rabbit_CaV1.1_vs_human_CaV1.2_global':sum(a==b for a,b in zip(aln12[0],aln12[1]))/aln12.shape[1],
 'rabbit_CaV1.1_vs_human_CaV1.1_global':sum(a==b for a,b in zip(aln11[0],aln11[1]))/aln11.shape[1],
 'rabbit_CaV1.1_vs_human_CaV1.3_global':sum(a==b for a,b in zip(aln13[0],aln13[1]))/aln13.shape[1]},indent=2))

s6=load_structure('6JP5'); lig=get_ligand(s6,'C5U'); chain=s6[0]['A']
rows=contacts(lig,chain,4.5); pocket=contact_residues(rows)
rows8=contacts(lig,chain,8.0); pocket8=contact_residues(rows8)
print('NIFEDIPINE_CONTACTS',len(rows),'residues_4.5A',len(pocket),'residues_8A',len(pocket8))
print('CONTACT_RESIDUES_4.5A',pocket)
print('LIGAND_SASA',json.dumps(ligand_sasa(s6,lig),indent=2))
print('LIGAND_BFACTOR',float(np.mean([a.bfactor for a in lig.get_atoms()])),float(np.min([a.bfactor for a in lig.get_atoms()])),float(np.max([a.bfactor for a in lig.get_atoms()])))
with open(OUT/'nifedipine_contacts_6JP5.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)

# Contact residue conservation across L-type isoforms.
conservation=[]
for rnum,rname in pocket:
    h12=map12.get(rnum); h11=map11.get(rnum); h13=map13.get(rnum)
    aa12=seq_human[h12-1] if h12 else '-'; aa11=seq_human11[h11-1] if h11 else '-'; aa13=seq_human13[h13-1] if h13 else '-'
    conservation.append({'rabbit_CaV1.1_resnum':rnum,'rabbit_aa':seq_rabbit[rnum-1],
                         'human_CaV1.2_resnum':h12,'human_CaV1.2_aa':aa12,
                         'human_CaV1.1_resnum':h11,'human_CaV1.1_aa':aa11,
                         'human_CaV1.3_resnum':h13,'human_CaV1.3_aa':aa13,
                         'human_CaV1.2_identical':aa12==seq_rabbit[rnum-1]})
with open(OUT/'nifedipine_pocket_conservation.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=conservation[0].keys(),delimiter='\t');w.writeheader();w.writerows(conservation)
print('POCKET_CONSERVATION',json.dumps({
 'contact_residues':len(conservation),
 'identical_in_human_CaV1.2':sum(x['human_CaV1.2_identical'] for x in conservation),
 'identical_in_human_CaV1.1':sum(x['rabbit_aa']==x['human_CaV1.1_aa'] for x in conservation),
 'identical_in_human_CaV1.3':sum(x['rabbit_aa']==x['human_CaV1.3_aa'] for x in conservation)},indent=2))
print('POCKET_TABLE')
for x in conservation: print(x)

# Human CaV1.2 DHP ligand structures and contact overlap.
struct_data={}
for pdb,comp in [('8WE8','6UB'),('8HMB','A1AC8')]:
    st=load_structure(pdb); lg=get_ligand(st,comp); ch=main_chain(st)
    rr=contacts(lg,ch,4.5); pp=contact_residues(rr)
    mapped_pocket=set(map12.get(n) for n,_ in pocket if map12.get(n))
    struct_data[pdb]={'structure':st,'ligand':lg,'chain':ch,'rows':rr,'residues':pp,
                      'overlap':sorted(mapped_pocket & set(n for n,_ in pp)),
                      'mapped_nifedipine_residues':sorted(mapped_pocket)}
    print('HUMAN_CAV12_LIGAND',pdb,comp,'contacts',len(rr),'residues',len(pp),'overlap_with_nifedipine',len(mapped_pocket & set(n for n,_ in pp)),'of',len(mapped_pocket))
    print('HUMAN_LIGAND_CONTACT_RESIDUES',pp)
    with open(OUT/f'{pdb}_{comp}_contacts.tsv','w') as f:
        w=csv.DictWriter(f,fieldnames=rr[0].keys(),delimiter='\t');w.writeheader();w.writerows(rr)

# Superimpose homologous pocket residues and compare DHP ligand poses.
def pocket_alignment(reference_structure, reference_lig, moving_structure, moving_lig, mapping, cutoff=8.0):
    ref_rows=contacts(reference_lig,reference_structure[0]['A'],cutoff)
    ref_nums=sorted(set(r['protein_resnum'] for r in ref_rows))
    move_chain=main_chain(moving_structure)
    ref_chain=main_chain(reference_structure)
    pairs=[]
    for rn in ref_nums:
        mn=mapping.get(rn)
        if mn is None: continue
        if (' ',rn,' ') in ref_chain and (' ',mn,' ') in move_chain:
            ra=ref_chain[(' ',rn,' ')]['CA'] if 'CA' in ref_chain[(' ',rn,' ')] else None; ma=move_chain[(' ',mn,' ')]['CA'] if 'CA' in move_chain[(' ',mn,' ')] else None
            if ra is not None and ma is not None: pairs.append((ra.coord,ma.coord,rn,mn))
    fixed=np.array([p[0] for p in pairs]); moving=np.array([p[1] for p in pairs])
    sup=SVDSuperimposer(); sup.set(fixed,moving); sup.run()
    rot,tran=sup.get_rotran()
    ref_lignp=np.array([a.coord for a in reference_lig.get_atoms() if a.element!='H'])
    mov_lignp=np.array([a.coord for a in moving_lig.get_atoms() if a.element!='H'])
    mov_transformed=np.array([x@rot+tran for x in mov_lignp])
    return {'pairs':pairs,'rmsd_A':float(sup.get_rms()),'rot':rot,'tran':tran,
            'ref_ligand_coords':ref_lignp,'moving_ligand_coords_transformed':mov_transformed,
            'ref_ligand':reference_lig,'moving_ligand':moving_lig}

# DHP graph comparison via CCD bond definitions.
ccd_nif=json.load(open(ROOT/'chemcomp_C5U.json'))
ccd_aml=json.load(open(ROOT/'chemcomp_6UB.json'))
ccd_ben=json.load(open(ROOT/'chemcomp_A1AC8.json'))
mol_nif=build_ligand_mol(lig,ccd_nif)
identity={'ccd_id':'C5U','ccd_name':ccd_nif['chem_comp']['name'],'ccd_formula':ccd_nif['chem_comp']['formula'],
          'rdkit_formula':rdMolDescriptors.CalcMolFormula(mol_nif),'ccd_weight':ccd_nif['chem_comp']['formula_weight'],
          'rdkit_weight':float(Descriptors.MolWt(mol_nif)),'rdkit_smiles':Chem.MolToSmiles(mol_nif,isomericSmiles=True),
          'heavy_atoms':mol_nif.GetNumHeavyAtoms(),'formal_charge':Chem.GetFormalCharge(mol_nif)}
print('LIGAND_IDENTITY',json.dumps(identity,indent=2))
w=Chem.SDWriter(str(OUT/'nifedipine_C5U_3D.sdf'));w.write(mol_nif);w.close()
for pdb,comp,ccd in [('8WE8','6UB',ccd_aml),('8HMB','A1AC8',ccd_ben)]:
    sd=struct_data[pdb]; mol_other=build_ligand_mol(sd['ligand'],ccd)
    pa=pocket_alignment(s6,lig,sd['structure'],sd['ligand'],map12,8.0)
    mcs=rdFMCS.FindMCS([mol_nif,mol_other],timeout=60,ringMatchesRingOnly=True,completeRingsOnly=True,bondCompare=rdFMCS.BondCompare.CompareOrder)
    query=Chem.MolFromSmarts(mcs.smartsString)
    match_nif=mol_nif.GetSubstructMatch(query); match_other=mol_other.GetSubstructMatch(query)
    rmsd=None
    if match_nif and match_other:
        a=pa['ref_ligand_coords'][list(match_nif)]; b=pa['moving_ligand_coords_transformed'][list(match_other)]
        rmsd=float(np.sqrt(np.mean(np.sum((a-b)**2,axis=1))))
    ref_cent=pa['ref_ligand_coords'].mean(axis=0); mov_cent=pa['moving_ligand_coords_transformed'].mean(axis=0)
    # Transfer nifedipine pose into human CaV1.2 and assess geometric contacts/clashes.
    # Human coordinates are transformed back to the nifedipine reference frame.
    inv_rot=pa['rot'].T
    human_atoms=[]
    for atom in sd['chain'].get_atoms():
        if atom.element=='H' or atom.get_parent().id[0]!=' ': continue
        refcoord=atom.coord@pa['rot']+pa['tran']
        human_atoms.append((atom,refcoord))
    transfer=[]
    for la in lig.get_atoms():
        if la.element=='H': continue
        ds=[(float(np.linalg.norm(la.coord-c)),a) for a,c in human_atoms]
        d,a=min(ds,key=lambda x:x[0])
        transfer.append((d,a))
    summary={'pdb':pdb,'ligand':comp,'protein_pocket_superposition_RMSD_A':pa['rmsd_A'],
             'superposition_pairs':len(pa['pairs']),'DHP_MCS_atoms':mcs.numAtoms,
             'DHP_MCS_RMSD_after_protein_alignment_A':rmsd,
             'ligand_centroid_separation_A':float(np.linalg.norm(ref_cent-mov_cent)),
             'transferred_nifedipine_atom_contacts_under_4.5A':sum(d<4.5 for d,a in transfer),
             'transferred_nifedipine_atom_contacts_under_3.5A':sum(d<3.5 for d,a in transfer),
             'transferred_nifedipine_atom_clashes_under_2.5A':sum(d<2.5 for d,a in transfer),
             'minimum_transferred_nifedipine_atom_distance_A':min(d for d,a in transfer)}
    print('DHP_COMPARISON',json.dumps(summary,indent=2))
    sd['comparison']=summary

# Save all quantitative summaries.
summary={
 'ligand_identity':identity,
 'sequence_identity':{
  'rabbit_CaV1.1_vs_human_CaV1.2_global':sum(a==b for a,b in zip(aln12[0],aln12[1]))/aln12.shape[1],
  'rabbit_CaV1.1_vs_human_CaV1.1_global':sum(a==b for a,b in zip(aln11[0],aln11[1]))/aln11.shape[1],
  'rabbit_CaV1.1_vs_human_CaV1.3_global':sum(a==b for a,b in zip(aln13[0],aln13[1]))/aln13.shape[1]},
 'nifedipine_6JP5':{'contact_rows_4.5A':len(rows),'contact_residues_4.5A':len(pocket),
  'contact_residues_8A':len(pocket8),**ligand_sasa(s6,lig),
  'ligand_bfactor_mean':float(np.mean([a.bfactor for a in lig.get_atoms()])),
  'ligand_bfactor_min':float(np.min([a.bfactor for a in lig.get_atoms()])),
  'ligand_bfactor_max':float(np.max([a.bfactor for a in lig.get_atoms()])),
  'pocket_identical_human_CaV1.2':sum(x['human_CaV1.2_identical'] for x in conservation),
  'pocket_identical_human_CaV1.1':sum(x['rabbit_aa']==x['human_CaV1.1_aa'] for x in conservation),
  'pocket_identical_human_CaV1.3':sum(x['rabbit_aa']==x['human_CaV1.3_aa'] for x in conservation)},
 'human_CaV1.2':{p:{'contact_residues':len(sd['residues']),'overlap_with_nifedipine_pocket':len(sd['overlap']),
                    'mapped_nifedipine_pocket_residues':len(sd['mapped_nifedipine_residues']),
                    'comparison':sd.get('comparison')} for p,sd in struct_data.items()}}
json.dump(summary,open(OUT/'structure_summary.json','w'),indent=2)
print('WROTE',OUT/'structure_summary.json')
