from concurrent.futures import ThreadPoolExecutor
import requests
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from io import StringIO

def pdb(i):
 r=requests.get(f'https://files.rcsb.org/download/{i}.cif',timeout=12)
 if r.ok:
  d=MMCIF2Dict(StringIO(r.text));print(i,d.get('_entity.pdbx_description'),list(zip(d.get('_chem_comp.id',[]),d.get('_chem_comp.name',[]))),d.get('_refine.ls_d_res_high'))
def pub():
 r=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mitapivat/property/Title,MolecularFormula,InChIKey,SMILES/JSON',timeout=12);print(r.status_code,r.text[:1700])
def ncbi():
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi';r=requests.get(u,params={'db':'clinvar','term':'PKLR[gene] AND "Pyruvate kinase deficiency of red cells"[trait]','retmode':'json','retmax':5},timeout=12);print(r.text)
with ThreadPoolExecutor() as e:
 list(e.map(pdb,['6E0A','6E0B','6E0C','6E0D','6E0E','6E0F','6E0G','6E0H','6E0I','2VGB','2VGI']))
 list(e.map(lambda f:f(),[pub,ncbi]))
