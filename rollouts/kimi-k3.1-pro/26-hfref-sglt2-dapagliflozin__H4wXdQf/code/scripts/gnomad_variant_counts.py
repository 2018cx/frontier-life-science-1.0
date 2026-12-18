import requests,json
url='https://gnomad.broadinstitute.org/api'
q='query{transcript(transcript_id:"ENST00000330498",reference_genome:GRCh38){transcript_id variants(dataset:gnomad_r4){variant_id consequence rsids joint{ac an homozygote_count hemizygote_count populations{id ac an homozygote_count hemizygote_count}}}}}'
r=requests.post(url,json={'query':q},timeout=300)
open('/app/analysis/raw/gnomad_slc5a2_full.json','w').write(r.text)
print(r.status_code,len(r.text),r.text[:300])
if r.ok:
 d=r.json()['data']['transcript']['variants'];print('Variants',len(d))
 print('Consequences')
 from collections import Counter
 print(Counter(v['consequence'] for v in d))
 mice=[v for v in d if v['consequence'] in ['stop_gained','frameshift_variant','splice_donor_variant','splice_acceptor_variant','start_lost','stop_lost']]
 print('LoF candidates',len(mice))
 for v in sorted(mice,key=lambda v:v['joint']['ac'],reverse=True)[:15]:print(v)
 print('Observed homozygous LoF',sum(v['joint']['homozygote_count'] or 0 for v in mice))
