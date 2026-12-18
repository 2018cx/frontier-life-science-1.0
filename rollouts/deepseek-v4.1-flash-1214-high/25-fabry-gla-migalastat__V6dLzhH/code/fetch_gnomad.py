import requests,json
q='''query { gene(gene_id:"ENSG00000102393", reference_genome:GRCh38){ gene_id symbol chrom start stop strand gnomad_constraint{pli pLI oe_lof oe_lof_lower oe_lof_upper oe_lof_percentile oe_mis oe_mis_lower oe_mis_upper lof_z mis_z obs_lof exp_lof obs_mis exp_mis} variants(dataset:gnomad_r4){variant_id hgvsc hgvsp lof lof_filter consequence_in_canonical_transcript joint{ac an homozygote_count hemizygote_count filters fafmax{faf95_max faf95_max_gen_anc}}}} }'''
r=requests.post('https://gnomad.broadinstitute.org/api',json={'query':q},timeout=120); print(r.status_code,len(r.content)); r.raise_for_status(); j=r.json();
if j.get('errors'): print(j['errors'])
open('/app/analysis/gnomad_gla_r4.json','w').write(json.dumps(j['data']['gene'],indent=2))
g=j['data']['gene']; print('constraint',g['gnomad_constraint']); print('variants',len(g['variants']))
