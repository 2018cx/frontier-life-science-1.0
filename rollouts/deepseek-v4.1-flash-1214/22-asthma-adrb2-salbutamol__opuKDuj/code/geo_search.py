import net, requests, json, sys, time
queries={
'salbutamol_asm':'(salbutamol OR albuterol) AND "airway smooth muscle"',
'agonist_human_asm':'("airway smooth muscle") AND (formoterol OR terbutaline OR fenoterol OR isoproterenol OR epinephrine)',
'asm_asthma_human':'"airway smooth muscle" AND asthma AND "Homo sapiens"[Organism]',
'asm_singlecell':'"airway smooth muscle" AND (single-cell OR single cell) AND "Homo sapiens"[Organism]',
'asthma_airway_rnaseq':'asthma AND airway AND "Homo sapiens"[Organism] AND (RNA-seq OR transcriptome)'
}
out={}
for key,q in queries.items():
 p={'db':'gds','term':q,'retmode':'json','retmax':40,'sort':'relevance'}
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params=p,timeout=30).json()
 ids=r['esearchresult']['idlist']; out[key]={'query':q,'count':r['esearchresult']['count'],'ids':ids}
 print('\n',key,'count',out[key]['count'])
 if ids:
  p={'db':'gds','id':','.join(ids),'retmode':'json'}
  s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params=p,timeout=30).json()['result']
  out[key]['records']=[]
  for i in ids:
   x=s[i]; rec={'id':i,'acc':x.get('accession'),'title':x.get('title'),'type':x.get('entrytype'),'taxon':x.get('taxon'),'n':x.get('n_samples'),'date':x.get('pdat')}
   out[key]['records'].append(rec)
   print(' ',rec['acc'],rec['type'],rec['n'],rec['taxon'],rec['title'][:180])
 time.sleep(1)
open('/app/data/geo_search.json','w').write(json.dumps(out,indent=2))
