import requests,json,concurrent.futures
from rdkit import Chem
p=Chem.SDMolSupplier('drug.raw',removeHs=False)[0]
sm=Chem.MolToSmiles(Chem.RemoveHs(p)); print('exact canonical smiles',sm)
values=[{'value':s,'descriptor_type':'SMILES','match_type':k} for s,k in [(sm,'graph-exact'),(sm,'graph-strict'),(sm,'graph-relaxed-stereo')]]
queries=[{'query':{'type':'terminal','service':'chemical','parameters':v},'return_type':'mol_definition'} for v in values]
queries+=[{'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_chem_comp_descriptor.InChIKey','operator':'exact_match','value':Chem.MolToInchiKey(p)}},'return_type':'mol_definition'}]
def f(q):
 r=requests.get('https://search.rcsb.org/rcsbsearch/v2/query',params={'json':json.dumps(q)},timeout=14); print(q['query']['parameters'],r.status_code,r.text[:1200],flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,queries))
