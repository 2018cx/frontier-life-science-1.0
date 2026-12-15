import requests, json, time, numpy as np
RES='/app/proof/results'
rows=[l.split('\t') for l in open(f'{RES}/plp_variants.tsv').read().splitlines()[1:]]
variants=[(int(p),r,a) for p,r,a,*_ in rows]
URL='https://gnomad.broadinstitute.org/api'
def chunk_query(items):
    parts=[]
    for k,(pos,ref,alt) in items:
        vid=f"1-{pos}-{ref}-{alt}"
        parts.append(f'v{k}: variant(variantId: "{vid}", dataset: gnomad_r4) {{ variant_id genome {{ ac an af }} exome {{ ac an af }} sortedTranscriptConsequences {{ hgvsp gene_symbol canonical }} }}')
    return 'query {\n'+'\n'.join(parts)+'\n}'
res={}
items=list(enumerate(variants))
for i in range(0,len(items),20):
    q=chunk_query(items[i:i+20])
    for attempt in range(4):
        try:
            r=requests.post(URL,json={'query':q},timeout=60)
            d=r.json()
            if 'data' in d and d['data']: break
            print('retry',attempt,str(d)[:120])
        except Exception as e:
            print('err',attempt,str(e)[:80])
        time.sleep(3)
    else: raise SystemExit('failed batch')
    res.update(d['data']); time.sleep(0.5)
out=[]
for k,(pos,ref,alt) in items:
    v=res.get(f'v{k}')
    rec={'pos':pos,'ref':ref,'alt':alt}
    if not v:
        rec['status']='absent_in_gnomad_r4'; rec['af_genome']=0.0; rec['ac_genome']=0; rec['an_genome']=0
    else:
        g=v.get('genome') or {}; e=v.get('exome') or {}
        rec.update({'status':'present','ac_genome':g.get('ac'),'an_genome':g.get('an'),'af_genome':g.get('af'),
                    'ac_exome':e.get('ac'),'an_exome':e.get('an'),
                    'gnomad_hgvsp':[t.get('hgvsp') for t in v.get('sortedTranscriptConsequences',[]) if t.get('gene_symbol')=='PKLR' and t.get('canonical')]})
    out.append(rec)
json.dump(out, open(f'{RES}/gnomad_plp_frequencies.json','w'),indent=1)
present=[r for r in out if r['status']=='present']
afs=[r['af_genome'] for r in present if r['af_genome'] is not None]
print('total PLP alleles queried:', len(out))
print('absent from gnomAD r4:', sum(1 for r in out if r['status']=='absent_in_gnomad_r4'))
print('present:', len(present))
if afs:
    print('genome AF max: %.2e  median: %.2e' % (max(afs), float(np.median(afs))))
    print('present with AF<1e-4:', sum(a<1e-4 for a in afs), '/', len(afs))
    print('present with AF<1e-3:', sum(a<1e-3 for a in afs), '/', len(afs))
print('\nmost frequent 5:')
for r in sorted(present,key=lambda x:-(x['af_genome'] or 0))[:5]:
    print(' ', r['pos'],r['ref']+'>'+r['alt'],'AC',r['ac_genome'],'AN',r['an_genome'],'AF %.2e'%r['af_genome'], r.get('gnomad_hgvsp'))
print('\nsample absent:', [ (r['pos'],r['ref']+'>'+r['alt']) for r in out if r['status']=='absent_in_gnomad_r4'][:8])
