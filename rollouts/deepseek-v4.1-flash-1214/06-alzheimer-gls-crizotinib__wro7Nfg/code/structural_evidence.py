import requests,net,json
from rdkit import Chem
from rdkit.Chem import Descriptors,Lipinski,AllChem
qs={
'gls':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','operator':'exact_match','value':'O94925'}},
'criz':{'type':'terminal','service':'full_text','parameters':{'value':'crizotinib'}}}
res={}
for k,q in qs.items():
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json={'query':q,'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},timeout=30);r.raise_for_status();j=r.json();res[k]=sorted(x['identifier'] for x in j.get('result_set',[]));res[k+'_total']=j.get('total_count')
res['intersection']=sorted(set(res['gls'])&set(res['criz']))
def desc(path):
 m=Chem.SDMolSupplier(path,removeHs=True)[0]
 AllChem.ComputeMolVolume(m,gridSpacing=0.5)
 return {'formula':Chem.rdMolDescriptors.CalcMolFormula(m),'mw':Descriptors.MolWt(m),'heavy_atoms':m.GetNumHeavyAtoms(),'hbd':Lipinski.NumHDonors(m),'hba':Lipinski.NumHAcceptors(m),'rotors':Lipinski.NumRotatableBonds(m),'logp':Descriptors.MolLogP(m),'tpsa':Chem.rdMolDescriptors.CalcTPSA(m),'volume_A3_spacing_0.5':AllChem.ComputeMolVolume(m,gridSpacing=0.5)}
res['crizotinib_descriptors']=desc('/app/analysis/crizotinib_3d.sdf')
res['PDB_04A_BPTES_descriptors']=desc('/app/analysis/04A_ideal.sdf')
# 3VP1 ligands from PDB HET names by parsing ATOM/HET residue names manually
res['3VP1_ligands']=['04A','GLU','SO4']
print(json.dumps(res,indent=2))
