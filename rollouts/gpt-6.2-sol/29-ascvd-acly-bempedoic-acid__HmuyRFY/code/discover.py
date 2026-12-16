import requests, concurrent.futures,json
P='https://gtexportal.org/api/v2/'
search={'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','operator':'exact_match','value':'P53396'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}}
U={
'rcsb':('https://search.rcsb.org/rcsbsearch/v2/query',{'json':json.dumps(search)}),
'id':(P+'reference/gene',{'geneId':'ACLY','datasetId':'gtex_v8'}),
'id2':(P+'reference/gene',{'geneId':'SLC27A2','datasetId':'gtex_v8'}),
'v2':('https://www.ebi.ac.uk/gwas/api/v2/studies/GCST90002412',{}),
'finbucket':('https://storage.googleapis.com/storage/v1/b/finngen-public-data-r12/o',{'prefix':'summary_stats/finngen_R12_I9_CH','maxResults':12}),
'finfile':('https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_I9_CHD.gz',{}),
'glgcdir':('https://csg.sph.umich.edu/willer/public/glgc-lipids2021/',{}),
'cadcat':('https://www.ebi.ac.uk/gwas/api/v2/studies/GCST90132314',{}),
'cadftp':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/',{}),
'cadopen':('https://gwas.mrcieu.ac.uk/files/ieu-a-7/ieu-a-7.vcf.gz',{}),
'hpav':('https://www.proteinatlas.org/ENSG00000131473-ACLY.tsv',{}),
'hpav2':('https://www.proteinatlas.org/ENSG00000131473-ACLY.xml',{}),
'1000':('https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/',{}),
'nih1000':('https://ftp.ncbi.nlm.nih.gov/1000genomes/ftp/release/20130502/',{}),
'gv':('https://www.ebi.ac.uk/gwas/downloads/summary-statistics',{}),
'cvdkg':('https://portals.broadinstitute.org/cvdi/',{}),
'ldl2':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002412/harmonised/',{}),
'finldl':('https://www.finngen.fi/en/access_results',{}),
'partners':('https://www.cardiogramplusc4d.org/data-downloads/',{}),
'pub':('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/bempedoic%20acid/property/MolecularFormula,SMILES,InChIKey/JSON',{}),
'pubcoa':('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/bempedoyl-CoA/property/MolecularFormula,SMILES,InChIKey/JSON',{}),
}
def f(item):
 k,(url,q)=item
 try:
  r=requests.get(url,params=q,timeout=15,stream=True); print(k,r.status_code,r.headers.get('content-length'),r.url,flush=True)
  if r.ok and k not in {'finfile','cadopen'}:open('data/raw/'+k,'wb').write(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(22) as e:list(e.map(f,U.items()))
