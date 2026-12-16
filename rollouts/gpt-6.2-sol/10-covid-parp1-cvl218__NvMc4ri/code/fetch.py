from pathlib import Path
import json, requests, concurrent.futures
D=Path('/app/data/raw'); D.mkdir(exist_ok=True)
urls={
'GSE147507_counts.tsv.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147507/suppl/GSE147507_RawReadCounts_Human.tsv.gz',
'GSE147507.soft.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147507/soft/GSE147507_family.soft.gz',
'GSE157103_suppl.html':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157103/suppl/',
'GSE157103.soft.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157103/soft/GSE157103_family.soft.gz',
'GSE152418_suppl.html':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152418/suppl/',
'GSE152418.soft.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152418/soft/GSE152418_family.soft.gz',
'cvl_identity.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/CVL218/property/Title,InChIKey,SMILES,MolecularFormula/JSON',
'cvl.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/CVL218/record/SDF',
'cvl_aids.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71488522/aids/JSON',
'cvl_trials.json':'https://clinicaltrials.gov/api/v2/studies?query.term=CVL218&pageSize=100',
'parp1_uniprot.json':'https://rest.uniprot.org/uniprotkb/P09874.json',
'4R6E.cif':'https://files.rcsb.org/download/4R6E.cif',
'5DS3.cif':'https://files.rcsb.org/download/5DS3.cif',
}
def f(pair):
 n,u=pair
 try:
  r=requests.get(u,timeout=45); print(n,r.status_code,len(r.content),flush=True); (D/n).write_bytes(r.content) if r.ok or n=='cvl_aids.json' else None
 except Exception as e: print(n,e,flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(12) as e: list(e.map(f,urls.items()))
