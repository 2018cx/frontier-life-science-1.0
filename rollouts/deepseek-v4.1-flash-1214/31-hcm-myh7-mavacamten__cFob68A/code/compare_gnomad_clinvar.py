import json,re,collections,statistics
G=json.load(open('/app/data/raw/gnomad_myh7_variants.json'))['data']['gene']['variants']
gmap={}
for v in G:
    if len(v['ref'])==1 and len(v['alt'])==1:
        gmap[(v['pos'],v['ref'],v['alt'])]=(v.get('joint') or {})
rows=[]
for line in open('/app/data/raw/clinvar_myh7_esummaries.jsonl'):
    d=json.loads(line)['record']; gc=d.get('germline_classification') or {}; desc=gc.get('description','')
    traits=[t.get('trait_name','') for t in gc.get('trait_set') or []]
    hcm=any('hypertrophic cardiomyopathy' in x.lower() for x in traits)
    if desc in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'): cls='PLP'
    elif desc in ('Benign','Likely benign','Benign/Likely benign'): cls='BLB'
    elif desc=='Uncertain significance': cls='VUS'
    elif 'Conflicting' in desc or 'conflicting' in desc: cls='conflicting'
    else: cls='other'
    title=d.get('title','')
    if 'NM_000257.4' not in title: continue
    pc=d.get('protein_change','') or ''
    m=re.search(r'([A-Z*])(\d+)',pc); pos=int(m.group(2)) if m else None
    spdi=(d.get('variation_set') or [{}])[0].get('canonical_spdi','') or ''
    m=re.match(r'NC_000014\.9:(\d+):([^:]+):([^:]+)$',spdi)
    hit=None
    if m and len(m.group(2))==len(m.group(3))==1:
        hit=gmap.get((int(m.group(1))+1,m.group(2),m.group(3)))
    any_missing=hit is None and bool(m)
    ac=an=None
    if hit:
        ac=hit.get('ac');an=hit.get('an')
    rows.append(dict(accession=d.get('accession'),title=d.get('title'),cls=cls,hcm=hcm,desc=desc,pos=pos,ac=ac,an=an,observed=hit is not None and bool(ac),matched=hit is not None,review=gc.get('review_status',''),traits='; '.join(traits)))

def output(label,pred):
    rr=[x for x in rows if pred(x) and x['matched']]
    obs=[x for x in rr if x['observed']]
    acs=[x['ac'] for x in obs]
    print(label,'matched',len(rr),'AC>0',len(obs),f'({len(obs)/len(rr):.3f})' if rr else '', 'AC>=10',sum(a>=10 for a in acs),'AC>=100',sum(a>=100 for a in acs),'median_obs',statistics.median(acs) if acs else None,'max',max(acs) if acs else None)
output('HCM PLP',lambda x:x['hcm'] and x['cls']=='PLP')
output('HCM BLB',lambda x:x['hcm'] and x['cls']=='BLB')
output('HCM VUS',lambda x:x['hcm'] and x['cls']=='VUS')
output('non-HCM PLP',lambda x:(not x['hcm']) and x['cls']=='PLP')
print('\nHigh-AC HCM PLP variants:')
for x in sorted([x for x in rows if x['hcm'] and x['cls']=='PLP' and x['observed']],key=lambda x:-x['ac'])[:20]:
 print(x['ac'],x['an'],x['title'],'|',x['desc'],'|',x['review'],'|',x['traits'])
