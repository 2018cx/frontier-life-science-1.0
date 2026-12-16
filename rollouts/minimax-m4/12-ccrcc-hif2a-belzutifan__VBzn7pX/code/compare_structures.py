#!/usr/bin/env python3
"""Compare belzutifan/mouse 7W80 with human HIF-2A complexes 5TBM and 5UFP."""
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Superimposer import Superimposer
from pathlib import Path
import csv, json
import numpy as np

root=Path('/app/analysis'); rcsb=root/'rcsb'; out=root/'structure'; out.mkdir(exist_ok=True)
parser=MMCIFParser(QUIET=True)

def load(p):
    return parser.get_structure(p.stem,str(p))

def ligand_residue(model, comp):
    hits=[]
    for chain in model:
        for res in chain:
            if res.resname==comp:
                hits.append((chain,res))
    assert len(hits)==1,(comp,len(hits))
    return hits[0]

def contacts(model, comp, cutoff=4.0):
    _,lig=ligand_residue(model,comp)
    lig_atoms=[a for a in lig if a.element!='H']
    pairs=[]
    for chain in model:
        for res in chain:
            if res.id[0]!=' ': continue
            for atom in res:
                if atom.element=='H': continue
                for la in lig_atoms:
                    d=atom-la
                    if d<=cutoff:
                        pairs.append((float(d),chain.id,res.id[1],res.resname,atom.get_name(),la.get_name()))
    pairs.sort()
    residues={}
    for p in pairs:
        key=(p[1],p[2],p[3])
        if key not in residues or p[0]<residues[key][0]: residues[key]=p
    return pairs,residues

def source_info(p):
    D=MMCIF2Dict(str(p))
    info={}
    n=len(D['_entity.id'])
    for i in range(n):
        info[D['_entity.id'][i]]={'type':D['_entity.type'][i],'description':D['_entity.pdbx_description'][i]}
    # Polymer source records.
    for i in range(len(D['_entity_src_gen.entity_id'])):
        eid=D['_entity_src_gen.entity_id'][i]
        info.setdefault(eid,{}).update({
          'gene':D['_entity_src_gen.pdbx_gene_src_gene'][i],
          'common_name':D['_entity_src_gen.gene_src_common_name'][i],
          'scientific_name':D['_entity_src_gen.pdbx_gene_src_scientific_name'][i],
          'taxonomy_id':D['_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id'][i]})
    return D,info

records=[('7W80','72Q','B'),('5TBM','79A','A'),('5UFP','86D','A'),('9I64','A1I0H','A')]
structures={}; results={}
for pdb,comp,hif_chain in records:
    p=rcsb/f'{pdb}.cif'; s=load(p); m=s[0]
    D,info=source_info(p)
    pairs,res=contacts(m,comp)
    structures[pdb]=s
    results[pdb]={'comp':comp,'pairs':pairs,'residues':res,'D':D,'info':info,'hif_chain':hif_chain}
    print(f'\n### {pdb} ligand={comp}')
    print('title:',D['_struct.title'][0])
    print('resolution_A:',D.get('_refine.ls_d_res_high'))
    print('method:',D.get('_exptl.method'))
    print('HIF source:',info['2' if pdb=='7W80' else '1'])
    print('ligand atoms:',sum(1 for a in ligand_residue(m,comp)[1] if a.element!='H'))
    print('contacts<=4.0A residues:',len(res))
    print(' '.join(f'{r}{n}' for (c,n,r) in sorted(res,key=lambda x:x[1])))
    print('closest:',f'{pairs[0][0]:.3f} A',pairs[0][1:])
    json.dump({'pdb':pdb,'ligand':comp,'resolution_A':D.get('_refine.ls_d_res_high'),'method':D.get('_exptl.method'),
               'hif_source':info['2' if pdb=='7W80' else '1'],
               'contacts_4A':[{'chain':k[0],'residue_number':k[1],'resname':k[2],'min_distance_A':v[0],'protein_atom':v[4],'ligand_atom':v[5]} for k,v in sorted(res.items(),key=lambda kv:kv[0][1])]},
              open(out/f'{pdb}_contacts.json','w'),indent=2)

# Contact-set comparison using source-numbered residues. For 7W80, chain B auth numbers are mouse positions;
# human and mouse numbering is identical through residue 361 (verified separately).
def nums(pdb): return {n for (c,n,r) in results[pdb]['residues'] if c==results[pdb]['hif_chain']}
sets={pdb:nums(pdb) for pdb,_,_ in records}
for pdb in ['5TBM','5UFP','9I64']:
    inter=sets['7W80'] & sets[pdb]; union=sets['7W80'] | sets[pdb]
    print(f'\nCONTACT_OVERLAP 7W80 vs {pdb}: belzutifan={len(sets["7W80"])} comparator={len(sets[pdb])} intersection={len(inter)} union={len(union)} jaccard={len(inter)/len(union):.3f}')
    print('7W80-only',sorted(sets['7W80']-sets[pdb])); print(f'{pdb}-only',sorted(sets[pdb]-sets['7W80']))

# Pocket CA RMSD for shared contact positions, after superposition.
def ca_atoms(pdb, positions):
    chain=structures[pdb][0][results[pdb]['hif_chain']]
    return [(n,chain[(' ',n,' ')]) for n in sorted(positions) if (' ',n,' ') in chain]
for pdb in ['5TBM','5UFP','9I64']:
    shared=sets['7W80'] & sets[pdb]
    a1=ca_atoms('7W80',shared); a2=ca_atoms(pdb,shared)
    common=set(n for n,_ in a1)&set(n for n,_ in a2)
    a1=[x for x in a1 if x[0] in common]; a2=[x for x in a2 if x[0] in common]
    sup=Superimposer(); sup.set_atoms([r['CA'] for _,r in a1],[r['CA'] for _,r in a2]); sup.apply(structures[pdb][0].get_atoms())
    print(f'POCKET_CA_RMSD 7W80 vs {pdb}: n={len(a1)} rmsd={sup.rms:.3f} A')

# Chemical identity/similarity from component CIF descriptors.
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdFMCS
def comp_smiles(comp):
    D=MMCIF2Dict(str(rcsb/f'{comp}.cif'))
    vals=D.get('_pdbx_chem_comp_descriptor.descriptor',[])
    types=D.get('_pdbx_chem_comp_descriptor.type',[])
    pref=['SMILES_CANONICAL','SMILES']
    for t in pref:
        for typ,val in zip(types,vals):
            if typ==t:
                m=Chem.MolFromSmiles(val)
                if m: return val,m
    raise RuntimeError(comp)
mols={}
for comp in ['72Q','79A','86D','A1I0H']:
    smi,m=comp_smiles(comp); mols[comp]=m
    print(f'CHEM {comp} canonical_smiles={Chem.MolToSmiles(m,isomericSmiles=True)} heavy_atoms={m.GetNumHeavyAtoms()} formula={Chem.rdMolDescriptors.CalcMolFormula(m)}')
for comp in ['79A','86D','A1I0H']:
    a=mols['72Q']; b=mols[comp]
    fp_a=AllChem.GetMorganFingerprintAsBitVect(a,2,nBits=2048); fp_b=AllChem.GetMorganFingerprintAsBitVect(b,2,nBits=2048)
    tan=DataStructs.TanimotoSimilarity(fp_a,fp_b)
    mcs=rdFMCS.FindMCS([a,b],ringMatchesRingOnly=True,completeRingsOnly=False,timeout=20)
    print(f'CHEM_SIMILARITY 72Q vs {comp}: Morgan_r2_Tanimoto={tan:.3f} MCS_heavy_atoms={mcs.numAtoms}/{a.GetNumHeavyAtoms()}')
