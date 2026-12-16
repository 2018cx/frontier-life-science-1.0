import requests,concurrent.futures
urls={
 '1r46':'https://files.rcsb.org/download/1R46.cif', '1r47':'https://files.rcsb.org/download/1R47.cif','3gxt':'https://files.rcsb.org/download/3GXT.cif','3gxp':'https://files.rcsb.org/download/3GXP.cif','3h53':'https://files.rcsb.org/download/3H53.cif','3h54':'https://files.rcsb.org/download/3H54.cif','3h55':'https://files.rcsb.org/download/3H55.cif','3s5z':'https://files.rcsb.org/download/3S5Z.cif',
'pubchem':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/property/IUPACName,InChIKey,MolecularFormula/JSON',
'gla.fasta':'https://rest.uniprot.org/uniprotkb/P06280.fasta','naga.fasta':'https://rest.uniprot.org/uniprotkb/P17050.fasta',
'search':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=GLA%5Bgene%5D&retmax=10000&retmode=json',
'variation':'https://www.ebi.ac.uk/Proteins/api/variation/P06280',
'pdbe':'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P06280',
'mave':'https://api.mavedb.org/api/v1/score-sets/search',
'clinvar_index':'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/',
}
def f(e):
 k,u=e
 try:
  r=requests.get(u,timeout=20); print(k,r.status_code,len(r.content),r.text[:100].replace('\n',' '),flush=True)
  if r.ok: open('analysis/'+k+('.cif' if u.endswith('.cif') else ''),'wb').write(r.content)
 except Exception as x: print(k,x,flush=True)
with concurrent.futures.ThreadPoolExecutor(16) as p: list(p.map(f,urls.items()))
