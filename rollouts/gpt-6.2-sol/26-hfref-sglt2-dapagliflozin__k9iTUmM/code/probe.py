import requests,concurrent.futures
urls={
'gtex2':'https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=ENSG00000140675.12&datasetId=gtex_v8',
'gtex_gene1':'https://gtexportal.org/api/v2/reference/gene?geneId=SLC5A1&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38',
'geo':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141910/suppl/',
'geo2':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141910/matrix/',
'geo3':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141910/soft/',
'gwasmeta':'https://www.ebi.ac.uk/gwas/api/v2/studies?reportedTrait=heart%20failure&size=200',
'gwassearch':'https://www.ebi.ac.uk/gwas/api/search/studies?query=heart%20failure&size=100',
'gwasall':'https://www.ebi.ac.uk/gwas/api/search/downloads/studies/v1.0.3.txt',
'ct':'https://clinicaltrials.gov/api/v2/studies/NCT03036124',
'slc2ali':'https://rest.uniprot.org/uniprotkb/P31639.json',
'slc1ali':'https://rest.uniprot.org/uniprotkb/P13866.json',
'pcaids':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/9887712/aids/TXT',
'pcsdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/9887712/SDF',
'ensemblvep':'https://rest.ensembl.org/lookup/symbol/homo_sapiens/SLC5A2?content-type=application/json',
'pdbbind':'https://www.ebi.ac.uk/pdbe/api/pdb/entry/ligand_monomers/8hez',
}
def work(x):
 k,u=x
 try:
  r=requests.get(u,timeout=25); print(k,r.status_code,len(r.content),r.text[:240].replace('\n',' '));
  if r.ok:open(f'/app/data/raw/{k}','wb').write(r.content)
 except Exception as e:print(k,e)
with concurrent.futures.ThreadPoolExecutor(12) as p:list(p.map(work,urls.items()))
