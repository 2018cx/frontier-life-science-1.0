#!/usr/bin/env python3
"""Independent summaries of ClinVar/gnomAD PKLR records."""
import json, re, collections, math, csv, os
from scipy.stats import fisher_exact, mannwhitneyu
base='/app/data/raw'
C=json.load(open(base+'/clinvar_pkLR_20261208.json'))
G=json.load(open(base+'/gnomad_pkLR_gene.json'))['data']['gene']
V=G['variants']
gmap={(v['chrom'],int(v['pos']),v['ref'],v['alt']):v for v in V}

def sigcat(s):
    if s is None: return 'missing'
    s=s.lower().replace(' ','_')
    if s in ('pathogenic','likely_pathogenic','pathogenic/likely_pathogenic'): return 'P/LP'
    if s in ('benign','likely_benign','benign/likely_benign'): return 'B/LB'
    if s.startswith('conflicting'): return 'conflicting'
    if s=='uncertain_significance': return 'VUS'
    return 'other'
def consequence(v):
    return v.get('consequence') or 'missing'
def jaf(v):
    j=v.get('joint') or {}
    return (j.get('ac') or 0)/(j.get('an') or 1) if j.get('an') else None

# ClinVar summaries
print('CLINVAR_ROWS',len(C))
for field in ['CLNSIG','CLNREVSTAT','CLNVC','MC']:
    print(field,collections.Counter(r.get(field) for r in C).most_common())
print('CLNDN',collections.Counter(r.get('CLNDN') for r in C).most_common(20))
# disease trait flag
def has_pkdef(r):
    return 'Deficiency_of_pyruvate_kinase' in (r.get('CLNDN') or '')
print('PKDEF_TRAIT',sum(has_pkdef(r) for r in C))
print('PKDEF_BY_SIG',collections.Counter(r.get('CLNSIG') for r in C if has_pkdef(r)).most_common())
print('PKDEF_BY_MC',collections.Counter(r.get('MC') for r in C if has_pkdef(r)).most_common())
print('PKDEF_BY_REVIEW',collections.Counter(r.get('CLNREVSTAT') for r in C if has_pkdef(r)).most_common())
# protein positions from esummary
E=json.load(open(base+'/clinvar_pkLR_esummary.json'))['records']
pat=re.compile(r'p\.([A-Z][a-z]{2})(\d+)([A-Za-z=*]+)')
prot=[]
for k,r in E.items():
    m=pat.search(r.get('title',''))
    if m:
        prot.append({'uid':k,'pos':int(m.group(2)),'ref':m.group(1),'alt':m.group(3),'sig':r.get('germline_classification',{}).get('description'),'title':r.get('title'),'traits':[t.get('trait_name') for t in r.get('germline_classification',{}).get('trait_set',[])]})
print('PROTEIN_RECORDS',len(prot),'UNIQUE_POS',len(set(x['pos'] for x in prot)))
for cat in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic','Uncertain significance','Likely benign','Benign','Benign/Likely benign','Conflicting classifications of pathogenicity']:
    xs=[x for x in prot if x['sig']==cat]
    print('PROT',cat,'n',len(xs),'positions',sorted(set(x['pos'] for x in xs)))
# gnomAD
print('GNOMAD_VARIANTS',len(V))
print('GNOMAD_CONSTRAINT',json.dumps(G['gnomad_constraint'],sort_keys=True))
hc=[v for v in V if v.get('lof')=='HC']
print('GNOMAD_HC_LOF',len(hc),'observed',sum((v.get('joint') or {}).get('ac',0)>0 for v in hc),'homozygous',sum((v.get('joint') or {}).get('homozygote_count',0)>0 for v in hc),'max_joint_af',max(jaf(v) for v in hc))
print('GNOMAD_HC_LOF_TOP',[(v['variant_id'],v.get('hgvsp'),v.get('joint')) for v in sorted(hc,key=lambda v:-(jaf(v) or 0))[:10]])
# overlap and AF by ClinVar category
rows=[]
for r in C:
    k=(r['CHROM'],int(r['POS']),r['REF'],r['ALT']); v=gmap.get(k)
    rows.append({'clinvar_id':r['ID'],'sig':sigcat(r.get('CLNSIG')),'raw_sig':r.get('CLNSIG'),'consequence':r.get('MC'),'in_gnomad':v is not None,'jaf':jaf(v) if v else None,'gnomad_consequence':consequence(v) if v else None,'gnomad_hgvsp':v.get('hgvsp') if v else None,'pkdef':has_pkdef(r)})
print('OVERLAP',sum(x['in_gnomad'] for x in rows),'of',len(rows))
for cat in ['P/LP','B/LB','VUS','conflicting','other','missing']:
    xs=[x for x in rows if x['sig']==cat]
    present=[x for x in xs if x['in_gnomad']]
    af=[x['jaf'] for x in present if x['jaf'] is not None]
    print('CAT',cat,'n',len(xs),'present',len(present),'present_frac',len(present)/len(xs) if xs else None,'max_af',max(af) if af else None,'median_af',sorted(af)[len(af)//2] if af else None,'af>=1e-4',sum(a>=1e-4 for a in af),'af>=1e-3',sum(a>=1e-3 for a in af))
# Fisher presence P/LP vs B/LB
pl=[x for x in rows if x['sig']=='P/LP']; bl=[x for x in rows if x['sig']=='B/LB']
a=sum(x['in_gnomad'] for x in pl); b=len(pl)-a; c=sum(x['in_gnomad'] for x in bl); d=len(bl)-c
print('FISHER_PLP_vs_BLB_presence',a,b,c,d,fisher_exact([[a,b],[c,d]]))
# AF comparison among present
x=[z['jaf'] for z in pl if z['in_gnomad'] and z['jaf'] is not None]; y=[z['jaf'] for z in bl if z['in_gnomad'] and z['jaf'] is not None]
print('MWU_AF_PLP_vs_BLB',len(x),len(y),mannwhitneyu(x,y,alternative='two-sided'))
# output tables
os.makedirs('/app/analysis/tables',exist_ok=True)
with open('/app/analysis/tables/clinvar_gnomad_overlap.tsv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(rows)
with open('/app/analysis/tables/clinvar_pkLR_summary.tsv','w',newline='') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['field','value','count'])
    for field in ['CLNSIG','CLNREVSTAT','CLNVC','MC']:
        for val,n in collections.Counter(r.get(field) for r in C).most_common(): w.writerow([field,val,n])
    for val,n in collections.Counter(r.get('CLNDN') for r in C).most_common(): w.writerow(['CLNDN',val,n])
