import requests,concurrent.futures,json
q=lambda t:'https://search.rcsb.org/rcsbsearch/v2/query?json='+requests.utils.quote(json.dumps({'query':{'type':'terminal','service':'full_text','parameters':{'value':t}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':40}}}))
urls={'dupilumab':q('dupilumab'),'IL4RA':q('interleukin-4 receptor subunit alpha'),'catalog':'https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST006862','gwas ftp':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006862/','eqtl':'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/','finngen':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_J10_ASTHMA.gz','ensembl':'https://rest.ensembl.org/lookup/symbol/homo_sapiens/IL4R?content-type=application/json','geo':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4302&targ=self&form=text&view=quick'}
def get(k,v):
 try:
  with requests.get(v,timeout=12,stream=True) as r:
   s=next(r.iter_content(5000)).decode(errors='replace') if k!='finngen' else ''; print(k,r.status_code,r.headers.get('Content-Length'),s[:3400].replace('\n',' '),flush=True)
 except Exception as e: print(k,e)
with concurrent.futures.ThreadPoolExecutor() as ex: list(ex.map(lambda v:get(*v),urls.items()))
