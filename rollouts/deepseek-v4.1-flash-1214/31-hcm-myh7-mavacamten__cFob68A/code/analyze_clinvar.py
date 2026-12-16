import json,re,collections,csv
inp='/app/data/raw/clinvar_myh7_esummaries.jsonl'
rows=[]
for line in open(inp):
    uid=json.loads(line)['uid']; d=json.loads(line)['record']
    gc=d.get('germline_classification') or {}
    desc=(gc.get('description') or '').strip()
    traits=[t.get('trait_name','') for t in (gc.get('trait_set') or [])]
    hcm=any(re.search(r'hypertrophic cardiomyopathy',t,re.I) for t in traits)
    title=d.get('title','')
    canon=('NM_000257.4' in title)
    pc=d.get('protein_change','') or ''
    m=re.search(r'([A-Z*])(\d+)([A-Z*]|=|fs.*)$',pc)
    pos=int(m.group(2)) if m else None
    if desc in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'):
        cls='PLP'
    elif desc in ('Benign','Likely benign','Benign/Likely benign'):
        cls='BLB'
    elif desc=='Uncertain significance' or desc.startswith('Uncertain significance/') or desc.startswith('VUS'):
        cls='VUS'
    elif 'Conflicting' in desc or 'conflicting' in desc:
        cls='conflicting'
    else: cls='other'
    rows.append(dict(uid=uid,accession=d.get('accession'),title=title,desc=desc,cls=cls,traits='; '.join(traits),hcm=hcm,canon=canon,pc=pc,pos=pos,conseq=';'.join(d.get('molecular_consequence_list') or []),variant_type=d.get('obj_type',''),review=(gc.get('review_status') or ''),genes=';'.join(g.get('symbol','') for g in d.get('genes') or [])))

print('total records',len(rows),'unique accession',len(set(r['accession'] for r in rows)))
print('canonical NM_000257.4',sum(r['canon'] for r in rows),'HCM-tagged',sum(r['hcm'] for r in rows))
for subset,cond in [('all',lambda r:True),('canonical',lambda r:r['canon']),('HCM',lambda r:r['hcm']),('canonical+HCM',lambda r:r['canon'] and r['hcm'])]:
 c=collections.Counter(r['cls'] for r in rows if cond(r))
 print(subset,len([r for r in rows if cond(r)]),dict(c))
print('\nHCM-tagged PLP by consequence:')
c=collections.Counter(r['conseq'] for r in rows if r['hcm'] and r['cls']=='PLP');print(c)
print('\ncanonical HCM PLP protein region:')
ports=[r for r in rows if r['hcm'] and r['cls']=='PLP' and r['pos']]
reg=collections.Counter('motor_85-778' if 85<=r['pos']<=778 else 'lever_779-838' if 779<=r['pos']<=838 else 'tail_839-1935' if r['pos']>=839 else 'Nterm_1-84' for r in ports)
print(len(ports),reg)
for cls in ['PLP','VUS','BLB','conflicting']:
 rr=[r for r in rows if r['hcm'] and r['cls']==cls and r['pos']]
 print(cls,len(rr),collections.Counter('motor' if 85<=r['pos']<=778 else 'lever' if 779<=r['pos']<=838 else 'tail' if r['pos']>=839 else 'Nterm' for r in rr))
print('\nTop HCM PLP protein changes:')
print(collections.Counter(r['pc'] for r in rows if r['hcm'] and r['cls']=='PLP').most_common(20))
print('\nHCM PLP review status:')
print(collections.Counter(r['review'] for r in rows if r['hcm'] and r['cls']=='PLP'))
print('\nNon-HCM PLP trait examples:')
print(collections.Counter(r['traits'] for r in rows if (not r['hcm']) and r['cls']=='PLP').most_common(20))
# unique ACMG-ish strongest review and no conflicting? Also classify HCM specificity
print('\nPLP HCM vs non-HCM',sum(r['cls']=='PLP' and r['hcm'] for r in rows),sum(r['cls']=='PLP' and not r['hcm'] for r in rows))
# genes overlap counts for HCM PLP
print('HCM PLP gene field',collections.Counter(r['genes'] for r in rows if r['hcm'] and r['cls']=='PLP').most_common(10))
