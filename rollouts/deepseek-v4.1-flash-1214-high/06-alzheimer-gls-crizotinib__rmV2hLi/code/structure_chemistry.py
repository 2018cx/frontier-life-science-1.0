from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from rdkit import Chem
from rdkit.Chem import Descriptors,Crippen,rdMolDescriptors
import json,numpy as np,pandas as pd
parser=MMCIFParser(QUIET=True)
rows=[];contacts=[]
for pdb in ['3UNW','3UO9','8SZJ','6LOX','9PIA']:
 s=parser.get_structure(pdb,f'/app/analysis/data/{pdb}.cif');model=next(s.get_models())
 pchains=[ch for ch in s.get_chains() if any(r.id[0]==' ' and is_aa(r,standard=True) for r in ch)]
 ligands=sorted(set(r.resname for ch in s.get_chains() for r in ch if r.id[0].startswith('H_') and r.resname!='HOH'))
 rows.append({'pdb':pdb,'protein_chains':';'.join(ch.id for ch in pchains),'ligands_excluding_water':';'.join(ligands)})
 if pdb=='3UNW':
  # For each L-glutamate heterogen, select the protein chain making the closest contact.
  glns=[r for ch in s.get_chains() for r in ch if r.resname=='GLU' and r.id[0].startswith('H_')]
  for gi,gl in enumerate(glns):
   la=[a for a in gl if a.element!='H'];best=None
   for ch in pchains:
    loc=[]
    for r in ch:
     if not (r.id[0]==' ' and is_aa(r,standard=True)):continue
     for a in r:
      if a.element=='H':continue
      d=min(np.linalg.norm(a.coord-b.coord) for b in la)
      if d<=4.5:loc.append((d,r.id[1],r.resname,a.name))
    if loc and (best is None or min(x[0] for x in loc)<best[0]):best=(min(x[0] for x in loc),ch.id,loc)
   if best:
    for d,rno,rn,an in best[2]:contacts.append((gi,best[1],rno,rn,an,d))
# One row per contacted residue, minimum heavy-atom distance.
c=pd.DataFrame(contacts,columns=['ligand_index','protein_chain','resno','resname','atom','minimum_distance_A'])
if len(c):c=(c.sort_values('minimum_distance_A').drop_duplicates(['ligand_index','protein_chain','resno']))
uni=json.load(open('/app/analysis/data/uniprot_O94925.json'));seq=uni['sequence']['value']
bs=[f.get('location',{}).get('start',{}).get('value') for f in uni['features'] if f['type']=='Binding site']
mol=Chem.MolFromMolFile('/app/analysis/data/crizotinib_pubchem_3d.sdf',removeHs=True)
props={'canonical_smiles':Chem.MolToSmiles(mol,isomericSmiles=True),'MW_Da':Descriptors.MolWt(mol),
 'crippen_logP':Crippen.MolLogP(mol),'TPSA_A2':rdMolDescriptors.CalcTPSA(mol),'HBD':rdMolDescriptors.CalcNumHBD(mol),
 'HBA':rdMolDescriptors.CalcNumHBA(mol),'rotatable_bonds':rdMolDescriptors.CalcNumRotatableBonds(mol),
 'aromatic_rings':rdMolDescriptors.CalcNumAromaticRings(mol),'formal_charge':Chem.GetFormalCharge(mol)}
pd.DataFrame(rows).to_csv('/app/analysis/output/GLS_O94925_representative_structures.tsv',sep='\t',index=False)
c.to_csv('/app/analysis/output/GLS_O94925_3UNW_glutamate_contacts.tsv',sep='\t',index=False)
pd.DataFrame([props]).to_csv('/app/analysis/output/crizotinib_properties.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).to_string(index=False))
print('\nUniProt O94925 sequence length',len(seq),'binding-residue identities',[(i,seq[i-1]) for i in bs])
print('\n3UNW GLU contacts <=4.5A',sorted(set((x[2],x[3]) for x in contacts)))
print('\ncrizotinib',props)
