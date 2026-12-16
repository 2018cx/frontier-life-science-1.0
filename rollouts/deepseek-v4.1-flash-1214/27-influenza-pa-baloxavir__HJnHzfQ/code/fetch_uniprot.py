import sys, requests, json, time
sys.path.insert(0,'/app/analysis'); import netfetch
for label,tax in [('A','11320'),('B','11520')]:
 q=f'(taxonomy_id:{tax}) AND (gene:PA OR protein_name:"Polymerase acidic protein" OR protein_name:"Polymerase acidic")'
 base='https://rest.uniprot.org/uniprotkb/search'
 params={'query':q,'format':'json','size':500,'fields':'accession,id,protein_name,gene_names,organism_name,organism_id,length,reviewed,sequence'}
 r=netfetch.fetch(base+'?'+requests.compat.urlencode(params),timeout=90)
 j=r.json(); print(label,'status',r.status_code,'bytes',len(r.content),'count',len(j.get('results',[])),'next',j.get('next'))
 out=f'/app/analysis/data/uniprot_pa_{label}_p1.json'; open(out,'wb').write(r.content)
 rows=[]
 for x in j.get('results',[]):
  rows.append({'accession':x.get('primaryAccession'),'id':x.get('uniProtkbId'),'organism':x.get('organism',{}).get('scientificName'),'taxid':x.get('organism',{}).get('taxonId'),'length':x.get('sequence',{}).get('length'),'reviewed':x.get('entryType',''),'seq':x.get('sequence',{}).get('value','')})
 print(label,'example',rows[0] if rows else None)
