from common import *
def search(s):
 kind,q=s.split(' ',1)
 name=kind+'_'+re.sub('[^a-zA-Z0-9]','-',q)+'.json'
 if kind=='ct':
  fields='NCTId,Condition,InterventionName,OutcomeMeasureTitle'
  p={'query.term':q,'filter.advanced':'AREA[HasResults]true','fields':fields,'countTotal':'true','pageSize':1000}
  j=json.loads(get('https://clinicaltrials.gov/api/v2/studies',name,p))
  return (q,j['totalCount'],[(e['protocolSection']['identificationModule']['nctId'],[m.get('title') for m in e.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[])][:2]) for e in j['studies']][:18])
 if kind=='un':
  p={'query':q,'format':'tsv','fields':'accession,gene_primary,organism_name,xref_pdb'}
  return get('https://rest.uniprot.org/uniprotkb/search',name,p).decode()[:3000]
 if kind=='bs':
  j=json.loads(get('https://www.ebi.ac.uk/biostudies/api/v1/search',name,{'query':q,'pageSize':100}))
  return (s,j['totalHits'],[(a['accession'],a.get('type'),re.findall('(?i)atp4a|atp4b|omeprazole|gastric|parietal|atpase|acid|stomach|secretion|pump|intragastric|knockout|mutant|histamine|gastrin|structure',a['title'])) for a in j['hits'] if re.search('(?i)atp4a|atp4b|omeprazole|gastric|parietal|atpase|stomach|secretion|pump|intragastric',a['title'])][:35])
 if kind=='dc':
  j=json.loads(get('https://api.datacite.org/dois',name,{'query':q,'resource-type-id':'dataset','page[size]':100}))
  return (s,j['meta']['total'],[(a['id'],re.findall('(?i)atp4a|atp4b|omeprazole|gastric|parietal|atpase|acid|stomach|secretion|pump|intragastric|knockout|mutant|histamine|gastrin|structure|source data|raw|supplementary',a['attributes']['titles'][0]['title'])) for a in j['data'] if re.search('(?i)atp4a|atp4b|omeprazole|gastric|parietal|atpase|stomach|secretion|pump|intragastric',a['attributes']['titles'][0]['title'])][:30])
 if kind=='geo':
  return get('https://ftp.ncbi.nlm.nih.gov/geo/series/'+q[:-3]+'nnn/'+q+'/suppl/',name).decode()[:1800]
if __name__=='__main__':pool(search,sys.argv[1:])
