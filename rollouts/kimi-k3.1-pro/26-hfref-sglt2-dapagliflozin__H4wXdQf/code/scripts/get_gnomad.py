import requests,json
s=requests.Session()
for t in ['ClinVarVariant','ClinVarGenomicVariant','ClinvarVariant','GnomadVariant']:
 try:r=s.post('https://gnomad.broadinstitute.org/api',json={'query':'query{__type(name:"'+t+'"){fields{name args{}}}}'},timeout=60);print(t,r.text[:4000])
 except Exception as e: print(e)
# Current gene variant list has a minimal joint block not global arrays.
q='query{gene(gene_symbol:"SLC5A2",reference_genome:GRCh38){variants(dataset:gnomad_r4){variant_id consequence rsids joint{ac an homozygote_count hemizygote_count populations{id ac an homozygote_count hemizygote_count}} lof_curation{observed plof_flags}}}}}'
r=s.post('https://gnomad.broadinstitute.org/api',json={'query':q},timeout=180)
print('GNOMAD',r.status_code,len(r.text),r.text[:600]);open('/app/analysis/raw/gnomad_slc5a2_full.json','w').write(r.text)
# Clinvar variant fields must describe the exported public GraphQL model of ClinVar release
q='query{__type(name:"ClinVarVariant"){fields{name}}}'
r=s.post('https://gnomad.broadinstitute.org/api',json={'query':q},timeout=60);print('CVschema',r.text[:4000])
