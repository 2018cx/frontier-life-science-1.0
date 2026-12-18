import requests,pathlib,json,time
out=pathlib.Path('/app/data');s=requests.Session()
for gene in ['F12','PLG','F11']:
 r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'clinvar','term':f'({gene}[gene] OR {gene}[All Fields])','retmode':'json','retmax':1000},timeout=90)
 d=r.json()['esearchresult'];ids=d['idlist'];print(gene,d['count'],len(ids));out.joinpath(f'clinvar_{gene}_search.json').write_text(r.text)
 if ids:
  out.joinpath(f'clinvar_{gene}_summary_0.json').write_text(s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'clinvar','id':','.join(ids),'retmode':'json'},timeout=120).text)
 time.sleep(.5)
for gene in ['F12','PLG','F11']:
 r=s.get('https://rest.uniprot.org/uniprotkb/search',params={'query':f'gene_exact:{gene} AND organism_id:9606 AND reviewed:true','format':'json','size':1},timeout=90)
 for d in r.json()['results']:
  out.joinpath(d['primaryAccession']+'.json').write_text(json.dumps(d));print(gene,d['primaryAccession'],d['proteinDescription']['recommendedName']['fullName']['value'],d['sequence']['length'])
  for c in d['comments']:
   if c['commentType']=='DISEASE':print('DISEASE',c['disease']['diseaseId'],c['disease']['acronym'])
