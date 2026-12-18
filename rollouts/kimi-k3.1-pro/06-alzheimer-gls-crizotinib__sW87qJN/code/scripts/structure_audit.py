import requests,json,os,re,importlib.util
from rdkit import Chem
# PubChem raw SDF: positive identification of the compound under consideration.
r=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/11626560/SDF',timeout=90);r.raise_for_status();open('/app/data/crizotinib.sdf','w').write(r.text)
mol=Chem.MolFromMolBlock(r.text.replace('\n\n\n','\n\n'));inchi=Chem.MolToInchiKey(mol) if mol is not None else None
print('PubChem crizotinib InChIKey',inchi,'heavy atoms',mol.GetNumHeavyAtoms(),flush=True)
# RCSB chemical component chemistry is compared directly by InChIKey fingerprints / exact skeleton.
# UniProt cross-reference supplies only PDB IDs (no target or activity interpretation).
u=requests.get('https://rest.uniprot.org/uniprotkb/O94925.json',timeout=90).json()
ids=sorted({x['id'] for x in u['uniProtKBCrossReferences'] if x['database']=='PDB'})
print('GLS canonical O94925 PDB structures',len(ids),ids,flush=True)
os.makedirs('/app/data/GLS_structures',exist_ok=True)
records=[]
for i,pdbid in enumerate(ids):
 r=requests.get(f'https://files.rcsb.org/download/{pdbid}.cif',timeout=90)
 if r.status_code!=200:print('PDB download failed',pdbid,r.status_code);continue
 t=r.text;open(f'/app/data/GLS_structures/{pdbid}.cif','w').write(t)
 # Entity names (biological annotation) and components present in raw coordinates.
 entities=re.findall(r"(?s)^_entity_id\s+(\d+)\s+_entity\..*?",t)
 comps=sorted(set(re.findall(r'^HETATM\s+\d+\s+\S+\s+\S+\s+(\S+)\s+',t,re.M)))
 if not comps:comps=sorted(set(re.findall(r'^HETATM\s+\S+\s+\S+\s+\S+\s+(\S+)\s+',t,re.M)))
 # parse mmCIF with Bio.PDB for complete heteroatom inventory.
 try:
  from Bio.PDB import MMCIFParser
  with open('/dev/null','w') as null: pass
  structure=MMCIFParser(QUIET=True).get_structure(pdbid,f'/app/data/GLS_structures/{pdbid}.cif')
  comps=sorted({r.resname.strip() for model in structure for chain in model for r in chain if r.id[0].strip()})
 except Exception as e: print('parser',pdbid,e)
 rec={'pdb':pdbid,'components':comps}
 records.append(rec);print(pdbid,comps,flush=True)
json.dump(records,open('/app/analysis/outputs/gls_structure_components.json','w'),indent=2)
print('All ligand-like nonstandard residues excluding solvents and ions can be crosschecked to PubChem CID 11626560 next.')
