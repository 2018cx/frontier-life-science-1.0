import sys,requests,json,time,os
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
for ds in ['gnomad_r4','gnomad_r4_1','gnomad_r3','gnomad_r2_1']:
 q='''query($ds: DatasetId!) { gene(gene_symbol:"TTR", reference_genome:GRCh38) { gene_id symbol chrom start stop variants(dataset:$ds) { variant_id chrom pos ref alt rsids exome { ac an af homozygote_count filters } genome { ac an af homozygote_count filters } joint { ac an homozygote_count filters } transcript_consequence { transcript_id is_canonical hgvsc hgvsp major_consequence consequence_terms } } } }'''
 for attempt in range(6):
  r=requests.post('https://gnomad.broadinstitute.org/api',json={'query':q,'variables':{'ds':ds}},timeout=180)
  if r.status_code!=429: break
  time.sleep(10)
 print(ds,r.status_code,len(r.content),r.text[:300])
 if r.status_code==200 and 'errors' not in r.json(): open(f'/app/data/raw/gnomad_ttr_{ds}.json','w').write(r.text)
 time.sleep(8)
