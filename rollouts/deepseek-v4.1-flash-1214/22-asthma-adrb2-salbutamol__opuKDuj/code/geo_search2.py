import net,requests,json,time
queries={
'adrb2_asm':'ADRB2 AND "airway smooth muscle"',
'adrb2_knock':'ADRB2 AND (knockout OR knockdown OR silencing OR depletion) AND (airway OR bronchi OR lung OR smooth muscle)',
'beta_agonist_phospho':'("airway smooth muscle") AND (phosphoproteomic OR phosphoproteome OR phospho) AND (albuterol OR salbutamol OR beta agonist OR isoproterenol)',
'smooth_muscle_albuterol':'("smooth muscle") AND (salbutamol OR albuterol) AND "Homo sapiens"[Organism]',
'contractile_stimuli_asm':'"airway smooth muscle" AND (histamine OR carbachol OR methacholine OR acetylcholine) AND "Homo sapiens"[Organism]'
}
out={}
for key,q in queries.items():
 p={'db':'gds','term':q,'retmode':'json','retmax':50,'sort':'relevance'}
 j=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params=p,timeout=30).json(); ids=j['esearchresult']['idlist']
 print('\n###',key,j['esearchresult']['count'])
 rec=[]
 if ids:
  s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30).json()['result']
  for i in ids:
   x=s[i]; r={'id':i,'acc':x.get('accession'),'type':x.get('entrytype'),'title':x.get('title'),'taxon':x.get('taxon'),'n':x.get('n_samples')}; rec.append(r)
   if r['type'] in ['GSE','GDS']: print(r['acc'],r['n'],r['taxon'],r['title'][:180])
 out[key]={'count':j['esearchresult']['count'],'records':rec}; time.sleep(1)
open('/app/data/geo_search2.json','w').write(json.dumps(out,indent=2))
