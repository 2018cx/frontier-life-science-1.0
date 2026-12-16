#!/usr/bin/env python3
"""Direct structural analysis of human TNIK bound to rentosertib (PDB 8ZML).

No docking is used. The script verifies chemical identity, measures protein-ligand
contacts, checks reproducibility across the two crystal copies, and superposes
ATP-analog-bound TNIK structures to test ATP-site overlap.
"""
import os,json,math
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO
from Bio.Data.IUPACData import protein_letters_3to1
from rdkit import Chem
from rdkit.Chem import inchi, rdMolDescriptors

ROOT='/app/data/raw/target_drug'; TAB='/app/analysis/tables'; LOG='/app/analysis/logs'
os.makedirs(TAB,exist_ok=True); os.makedirs(LOG,exist_ok=True)
AA3={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL','TPO'}

def parse(pid):
    path=f'{ROOT}/{pid}.cif'; s=MMCIFParser(QUIET=True).get_structure(pid,path); d=MMCIF2Dict(path)
    return s,d

def heavy(atom): return atom.element.strip().upper()!='H'
def coords(atoms): return np.array([a.coord for a in atoms],dtype=float)
def lig_residues(chain,name): return [r for r in chain if r.resname==name]

def contacts(chain,lig,cutoff=4.0):
    latoms=[a for a in lig.get_atoms() if heavy(a)]
    rows=[]
    for res in chain:
        if res.id[0]!=' ' and res.resname not in AA3: continue
        for a in res.get_atoms():
            if not heavy(a): continue
            for l in latoms:
                dist=float(np.linalg.norm(a.coord-l.coord))
                if dist<=cutoff:
                    rows.append(dict(chain=chain.id,residue=res.resname,residue_number=int(res.id[1]),protein_atom=a.get_name(),ligand_atom=l.get_name(),ligand_element=l.element,protein_element=a.element,distance=dist,occupancy=float(l.get_occupancy()),ligand_b=float(l.get_bfactor()),protein_b=float(a.get_bfactor())))
    return pd.DataFrame(rows).sort_values('distance')

def polar(contact):
    return contact[(contact.protein_element.isin(['N','O','S']))&(contact.ligand_element.isin(['N','O','S']))&(contact.distance<=3.5)].copy()

def ca_map(chain):
    return {int(r.id[1]):r['CA'] for r in chain if r.id[0]==' ' and 'CA' in r}

def superpose(target_chain,ref_chain):
    ta=ca_map(target_chain); ra=ca_map(ref_chain); common=sorted(set(ta)&set(ra))
    fixed=[ta[i] for i in common]; moving=[ra[i] for i in common]
    sup=Superimposer(); sup.set_atoms(fixed,moving); sup.apply(ref_chain.get_atoms())
    return sup.rms,len(common),common

def native_pocket(chain,lig,cutoff=4.0):
    return {int(r.id[1]) for r in chain if (r.id[0]==' ' or r.resname in AA3) and any(heavy(a) and float(np.linalg.norm(a.coord-l.coord))<=cutoff for a in r.get_atoms() for l in lig.get_atoms() if heavy(l))}

# Chemical identity: PubChem record versus RCSB chemical component used in 8ZML.
pub=Chem.MolFromMolFile(f'{ROOT}/pubchem_cid164938183_2d.sdf',removeHs=True,sanitize=True)
rcsb=Chem.MolFromMolFile(f'{ROOT}/A1D8H_ideal.sdf',removeHs=True,sanitize=True)
import json as _json
pub_props=_json.load(open(f'{ROOT}/pubchem_cid164938183_properties.json'))['PropertyTable']['Properties'][0]
pub_syns=_json.load(open(f'{ROOT}/pubchem_cid164938183_synonyms.json'))['InformationList']['Information'][0]['Synonym']
comp=MMCIF2Dict(f'{ROOT}/A1D8H.cif')
chem={
 'pubchem_cid':164938183,
 'pubchem_title':pub_props['Title'],'pubchem_synonyms_include_rentosertib':'Rentosertib' in pub_syns,
 'pubchem_formula':rdMolDescriptors.CalcMolFormula(pub),'pubchem_molecular_weight':rdMolDescriptors.CalcExactMolWt(pub),
 'pubchem_canonical_smiles':Chem.MolToSmiles(pub,canonical=True),'pubchem_inchikey':inchi.MolToInchiKey(pub),
 'rcsb_component':'A1D8H','rcsb_component_name':comp['_chem_comp.name'][0],
 'rcsb_formula':rdMolDescriptors.CalcMolFormula(rcsb),'rcsb_molecular_weight':rdMolDescriptors.CalcExactMolWt(rcsb),
 'rcsb_canonical_smiles':Chem.MolToSmiles(rcsb,canonical=True),'rcsb_inchikey':inchi.MolToInchiKey(rcsb),
 'same_canonical_smiles':Chem.MolToSmiles(pub,canonical=True)==Chem.MolToSmiles(rcsb,canonical=True),
 'same_inchikey':inchi.MolToInchiKey(pub)==inchi.MolToInchiKey(rcsb),
 'same_formula':rdMolDescriptors.CalcMolFormula(pub)==rdMolDescriptors.CalcMolFormula(rcsb),
}
json.dump(chem,open(f'{TAB}/rentosertib_chemical_identity.json','w'),indent=1)

# Target identity and construct mapping.
uni=str(next(SeqIO.parse(f'{ROOT}/uniprot_Q9UKE5.fasta','fasta')).seq)
s8,d8=parse('8ZML')
model=s8[0]
seq=d8['_entity_poly.pdbx_seq_one_letter_code_can'][0].replace('\n','').replace(' ','')
construct_start=uni.find(seq[:30])+1
uniprot_json=json.load(open(f'{ROOT}/uniprot_Q9UKE5.json'))
atp_sites=[{'start':f['location']['start']['value'],'end':f['location']['end']['value'],'ligand':f.get('ligand',{}).get('name')} for f in uniprot_json.get('features',[]) if f.get('type')=='Binding site' and f.get('ligand',{}).get('name')=='ATP']
kinase_domains=[{'start':f['location']['start']['value'],'end':f['location']['end']['value'],'description':f.get('description')} for f in uniprot_json.get('features',[]) if f.get('type')=='Domain' and f.get('description')=='Protein kinase']
numbering_checks={}
for cid in ['A','B']:
    mismatches=[]; checked=0
    for res in s8[0][cid]:
        pos=int(res.id[1])
        if res.id[0]==' ':
            aa=protein_letters_3to1.get(res.resname.capitalize()); expected=uni[pos-1]; checked+=1
            if aa!=expected: mismatches.append((pos,res.resname,aa,expected))
        elif res.resname=='TPO':
            checked+=1
            if uni[pos-1]!='T': mismatches.append((pos,'TPO','T',uni[pos-1]))
    numbering_checks[cid]={'residues_checked':checked,'mismatches':mismatches}
json.dump({'pdb':'8ZML','polymer_entity':1,'uniprot':'Q9UKE5','organism':d8['_entity_src_gen.pdbx_gene_src_scientific_name'][0],'construct_sequence':seq,'construct_length':len(seq),'uniprot_length':len(uni),'construct_first_30_residue_uniprot_start':construct_start,'uniprot_protein_kinase_domains':kinase_domains,'uniprot_ATP_binding_sites':atp_sites,'auth_residue_numbering_checks':numbering_checks,'auth_residue_numbering_matches_uniprot_positions':all(len(v['mismatches'])==0 for v in numbering_checks.values())},open(f'{TAB}/8ZML_target_identity.json','w'),indent=1)

# Crystal and ligand-copy metrics.
summary={'pdb':'8ZML','method':d8['_exptl.method'][0],'resolution_A':float(d8['_refine.ls_d_res_high'][0]),'r_work':float(d8['_refine.ls_R_factor_R_work'][0]),'r_free':float(d8['_refine.ls_R_factor_R_free'][0]),'ligand_copies':[]}
all_contacts=[]; all_polar=[]; pockets=[]
for chain in model:
    for lig in lig_residues(chain,'A1D8H'):
        atoms=[a for a in lig.get_atoms() if heavy(a)]
        prot=[a for r in chain if r.id[0]==' ' for a in r.get_atoms() if heavy(a)]
        c=contacts(chain,lig); p=polar(c); pocket=sorted(native_pocket(chain,lig))
        pockets.append(set(pocket)); all_contacts.append(c); all_polar.append(p)
        summary['ligand_copies'].append({'chain':chain.id,'ligand_residue':int(lig.id[1]),'heavy_atoms':len(atoms),'mean_occupancy':float(np.mean([a.get_occupancy() for a in atoms])),'min_occupancy':float(np.min([a.get_occupancy() for a in atoms])),'mean_ligand_b':float(np.mean([a.get_bfactor() for a in atoms])),'mean_protein_b':float(np.mean([a.get_bfactor() for a in prot])),'n_contact_residues_4A':len(pocket),'pocket_residues':pocket,'n_atom_contacts_4A':len(c),'n_polar_contacts_3p5A':len(p)})
# Reproducibility across the two independent ligand copies in the asymmetric unit.
chainA=model['A']; chainB=model['B']; ligA=lig_residues(chainA,'A1D8H')[0]; ligB=lig_residues(chainB,'A1D8H')[0]
# Pair corresponding ligand atoms by atom name after superposing protein chains.
sup=Superimposer(); caA=ca_map(chainA); caB=ca_map(chainB); common=sorted(set(caA)&set(caB)); sup.set_atoms([caA[i] for i in common],[caB[i] for i in common]); sup.apply(ligB.get_atoms())
names=sorted(set(a.get_name() for a in ligA.get_atoms() if heavy(a))&set(a.get_name() for a in ligB.get_atoms() if heavy(a)))
d=np.array([np.linalg.norm(ligA[n].coord-ligB[n].coord) for n in names])
summary['copy_reproducibility']={'protein_ca_rmsd_A':float(sup.rms),'n_common_ca':len(common),'ligand_heavy_atom_rmsd_A':float(np.sqrt(np.mean(d**2))),'ligand_max_atom_deviation_A':float(d.max()),'pocket_jaccard':len(pockets[0]&pockets[1])/len(pockets[0]|pockets[1]),'pocket_intersection':sorted(pockets[0]&pockets[1])}
contacts_df=pd.concat(all_contacts,ignore_index=True); contacts_df.to_csv(f'{TAB}/8ZML_rentosertib_contacts_4A.tsv',sep='\t',index=False)
polar_df=pd.concat(all_polar,ignore_index=True); polar_df.to_csv(f'{TAB}/8ZML_rentosertib_polar_contacts_3p5A.tsv',sep='\t',index=False)
summary['polar_contacts']=polar_df[['chain','residue','residue_number','protein_atom','ligand_atom','distance']].to_dict('records')

# ATP-site test: superpose AMPPNP- and adenosine-bound TNIK onto 8ZML chain A.
target=model['A']; target_lig=lig_residues(target,'A1D8H')[0]; t_atoms=[a for a in target_lig.get_atoms() if heavy(a)]; tcoord=coords(t_atoms)
overlap=[]
for pid,lname in [('7XZR','ANP'),('8WM0','ADN'),('5D7A','58C')]:
    sr,dr=parse(pid); ref=sr[0]['A']; rlig=lig_residues(ref,lname)[0]
    rms,n,common=superpose(target,ref)
    ratoms=[a for a in rlig.get_atoms() if heavy(a)]; rcoord=coords(ratoms)
    dmat=np.linalg.norm(tcoord[:,None,:]-rcoord[None,:,:],axis=2); mind=dmat.min(axis=1)
    pocket_ref=native_pocket(ref,rlig); pocket_target=native_pocket(target,target_lig)
    overlap.append({'reference_pdb':pid,'reference_ligand':lname,'protein_ca_rmsd_A':float(rms),'n_common_ca':n,'ligand_centroid_distance_A':float(np.linalg.norm(tcoord.mean(axis=0)-rcoord.mean(axis=0))),'rentosertib_atoms_within_2A_of_reference_ligand_fraction':float((mind<=2.0).mean()),'rentosertib_atoms_within_3A_of_reference_ligand_fraction':float((mind<=3.0).mean()),'median_min_distance_A':float(np.median(mind)),'pocket_jaccard':len(pocket_ref&pocket_target)/len(pocket_ref|pocket_target),'pocket_intersection':sorted(pocket_ref&pocket_target),'pocket_target':sorted(pocket_target),'pocket_reference':sorted(pocket_ref)})
summary['atp_site_overlap']=overlap
json.dump(summary,open(f'{TAB}/8ZML_structural_analysis.json','w'),indent=1)
print(json.dumps(chem,indent=1)); print(json.dumps(summary,indent=1))
