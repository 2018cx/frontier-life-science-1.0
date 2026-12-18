import requests,json,os
s=requests.Session()
for t in ['TranscriptConsequence','VariantCooccurrence','CoincidentVariant','Variant']:
 r=s.post('https://gnomad.broadinstitute.org/api',json={'query':'query{__type(name:"'+t+'"){kind name fields{name args{name type{name}}}}}'},timeout=60)
 print(t,r.text[:8000])
q='''query{gene(gene_symbol:"SLC5A2",reference_genome:GRCh38){gene_id canonical_transcript_id transcripts{transcript_id variants(dataset:gnomad_r4){variant_id consequence rsids}}}}
'''
r=s.post('https://gnomad.broadinstitute.org/api',json={'query':q},timeout=180)
open('/app/analysis/raw/gnomad_slc5a2_variant_index.json','w').write(r.text)
print('gnomad',r.status_code,len(r.text),r.text[:500])
for q in ['"heart failure"','MONDO_0005044','"heart failure" fullPvalueSet:true']:
 r=s.get('https://www.ebi.ac.uk/gwas/api/search',params={'q':q,'rows':500,'filter':'resourcename:study'},timeout=120)
 d=r.json();print('QUERY',q,d['response']['numFound'])
 n=0
 for x in d['response']['docs']:
  if x.get('fullPvalueSet'):
   print({k:x[k] for k in ['id','accessionId','title','fullPvalueSet'] if k in x});n+=1
   if n>=10:break
