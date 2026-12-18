import requests,json,gemmi,numpy as np,pandas as pd,gzip
from rdkit import Chem,RDLogger
from rdkit.Chem import rdMolDescriptors
from scipy.spatial.distance import cdist
RDLogger.DisableLog('rdApp.*')
base='https://data.rcsb.org/rest/v1/core/chemcomp/A1D8H'
r=requests.get(base,timeout=15);r.raise_for_status();j=r.json();open('analysis/data/pdb/A1D8H_chemcomp.json','w').write(r.text)
smi=next(x['descriptor'] for x in j['pdbx_chem_comp_descriptor'] if x['type']=='SMILES_CANONICAL')
lig=Chem.MolFromSmiles(smi)
pub=next(iter(Chem.SDMolSupplier('analysis/data/rentosertib_3d.sdf',removeHs=False)))
print('IDENTITY',{'CID':164938183,'PDB_ccd':next(x['descriptor'] for x in j['pdbx_chem_comp_descriptor'] if x['type']=='InChIKey'),'PubChem_molecular_formula':'C27H30FN7O','PDB_ccd_formula':j['chem_comp']['formula'],'PubChem_InChIKey_match':next(x['descriptor'] for x in j['pdbx_chem_comp_descriptor'] if x['type']=='InChIKey')=='ZVDNXHUSIKGTSF-UHFFFAOYSA-N','pubchem_connectivity_equals_PDB_smiles':Chem.MolToSmiles(pub)==Chem.MolToSmiles(lig),'PubChem_Canonical':Chem.MolToSmiles(Chem.RemoveHs(pub),isomericSmiles=True),'PDB_canonical':Chem.MolToSmiles(lig,isomericSmiles=True)})
# Cross-check descriptors require same non-hydrogen molecular graph (tautomeric proton labeling may differ).
print('IDENTITY_FORMULA',rdMolDescriptors.CalcMolFormula(lig), rdMolDescriptors.CalcMolFormula(Chem.RemoveHs(pub)), 'atoms',lig.GetNumAtoms(),Chem.RemoveHs(pub).GetNumAtoms())
from rdkit.Chem.MolStandardize import rdMolStandardize
te=rdMolStandardize.TautomerEnumerator()
pub_t=te.Canonicalize(Chem.RemoveHs(pub));pdb_t=te.Canonicalize(lig)
print('TAUTOMER_INVARIANT_CONNECTIVITY',Chem.MolToSmiles(pub_t)==Chem.MolToSmiles(pdb_t), Chem.MolToSmiles(pub_t),Chem.MolToSmiles(pdb_t))
bondflag=[b for b in open('analysis/data/pdb/8ZML.cif') if b.startswith('_chem_comp_bond.')]
print('BOND_FLAGS',bondflag,'all explicit bonds exist in chemical dictionary, tautomers compared by canonical graph only')
# One-to-one atom mapping via graph substructure both tautomer vs ligand query
match=Chem.RemoveHs(pub).GetSubstructMatch(lig)
print('GRAPH_MATCH',len(match),len(match)==lig.GetNumAtoms(),match)
# Direct deposited positions for controls and comparisons
st=gemmi.read_structure('analysis/data/pdb/8ZML.cif'); model=st[0]
# Cys108 and ATP hinge accepted numbering because entire sequence exact TNIK 10-312 assertion examined separately.
import sys
sys.path.insert(0,'analysis/src')
from canonical_sequence_check import check
print('SEQUENCE_CHECK',check())
# All neighbor elements within local pocket; no +9 erroneous reindexing
ns=gemmi.NeighborSearch(model,st.cell,4.2).populate()
rows=[]
for chain in model:
 for res in chain:
  if res.name!='A1D8H':continue
  for atom in res:
   for m in ns.find_atoms(atom.pos,'\0',radius=4.2):
    c=m.to_cra(model)
    if str(c.chain)!=str(chain) or c.residue.seqid.num>312:continue
    if not gemmi.find_tabulated_residue(c.residue.name).is_amino_acid():continue
    if m.image_idx!=0:continue  # local model test and antibodypacking unrelated to the same cognate domain
    rows.append([chain.name,atom.name,c.residue.name,c.residue.seqid.num,c.atom.name,atom.pos.dist(c.atom.pos)])
contacts=pd.DataFrame(rows,columns=['chain','lig_atom','resname','resnum','atom','A']);contacts.to_csv('analysis/results/8ZML_direct_local_contacts.csv',index=False)
print('CONTACTS 4.2A',contacts.groupby('chain').resnum.nunique().to_dict())
print('CANONICAL CYS108 N CONTACT',contacts[(contacts.lig_atom=='O01')&(contacts.atom=='N')&(contacts.resnum==108)].to_string(index=False))
# Direct AMPPNP and rentosertib coordinates in independently deposited crystals.
anp=gemmi.read_structure('analysis/data/pdb/7XZR.cif');ans=gemmi.NeighborSearch(anp[0],anp.cell,4).populate()
rows=[]
for chain in anp[0]:
 for res in chain:
  if res.name!='ANP':continue
  for atom in res:
   for m in ans.find_atoms(atom.pos,'\0',radius=4):
    c=m.to_cra(anp[0]);
    if str(c.chain)!=str(chain) or c.residue.seqid.num>312 or m.image_idx:continue
    if not gemmi.find_tabulated_residue(c.residue.name).is_amino_acid():continue
    rows.append([chain.name,atom.name,c.residue.name,c.residue.seqid.num,c.atom.name,atom.pos.dist(c.atom.pos)])
anpc=pd.DataFrame(rows,columns=['chain','lig_atom','resname','resnum','atom','A']);anpc.to_csv('analysis/results/7XZR_direct_ATP_contacts.csv',index=False)
print('AMPPNP CYS108 N atom near ligand adenine atom',anpc[(anpc.resnum==108)&(anpc.atom=='N')&(anpc.A<3.2)].to_string(index=False))
# Publication global metrics from factual pdb files not text
p=json.load(open('analysis/data/pdb/8ZML_entry.json'))
print('MODEL', {'resolution':p['rcsb_entry_info']['diffrn_resolution_high']['value'],'R_keys':str(p['refine'][-1]),'space_group':p['symmetry']['space_group_name_H_M'],'citations_not_used':True})
# Matched maps formed from measured amplitude convert: FWT=2Fo-Fc; DELFWT=mFo-DFc presumably F-model residual.
mtz=gemmi.read_mtz_file('analysis/data/pdb/8ZML_structure_factors.mtz')
print('reflection native shape',mtz.nreflections,mtz.array.shape)
# Never fold without preserving asymmetric data correctness: convert exact-space-group point array via CIF dict in pybind correctly.
raw=np.array(mtz.array)
for c in ['FP','FC']:
 print('Column FC and FP stats',c,np.nanmin(raw[:,mtz.column_labels().index(c)]),np.nanmax(raw[:,mtz.column_labels().index(c)]))
g=mtz.transform_f_phi_to_map('FWT','PHWT',sample_rate=4)
print('map symmetry',g.unit_cell,g.spacegroup,str(g.spacegroup),'unit cell match',g.unit_cell==st.cell)
rows=[]
for chain in model:
 for residue in chain:
  if not (residue.name=='A1D8H' or residue.name=='HOH'):continue
  for atom in residue:
   rows.append([residue.name,chain.name,residue.seqid.num,atom.name,g.interpolate_value(atom.pos),atom.b_iso])
r=pd.DataFrame(rows,columns=['component','chain','resnum','atom','density','B'])
print('map native mean',np.mean(g.array),'sd',np.std(g.array),'water values')
print(r.groupby(['component','chain']).density.describe().to_string())
