#!/usr/bin/env python3
import json,collections,re,csv,math
from scipy.stats import fisher_exact,mannwhitneyu
C=json.load(open('/app/data/raw/clinvar_pkLR_20261208.json'))
G=json.load(open('/app/data/raw/gnomad_pkLR_gene.json'))['data']['gene']; V=G['variants']
gm={(v['chrom'],int(v['pos']),v['ref'],v['alt']):v for v in V}
def cat(s):
 s=(s or '').lower().replace(' ','_')
 if s in ['pathogenic','likely_pathogenic','pathogenic/likely_pathogenic']: return 'P/LP'
 if s in ['benign','likely_benign','benign/likely_benign']: return 'B/LB'
 if s=='uncertain_significance': return 'VUS'
 return 'other'
def af(v):
 j=v.get('joint') or {}; return (j.get('ac') or 0)/(j.get('an') or 1) if j.get('an') else None
def pkdef(r): return 'Deficiency_of_pyruvate_kinase' in (r.get('CLNDN') or '')
out={}
out['clinvar']={'rows':len(C),'pkdef_rows':sum(pkdef(r) for r in C),'sig':dict(collections.Counter(r.get('CLNSIG') for r in C)),'pkdef_sig':dict(collections.Counter(r.get('CLNSIG') for r in C if pkdef(r)))}
out['clinvar_plp_consequence']=dict(collections.Counter(r.get('MC') for r in C if cat(r.get('CLNSIG'))=='P/LP'))
out['clinvar_pkdef_plp_consequence']=dict(collections.Counter(r.get('MC') for r in C if cat(r.get('CLNSIG'))=='P/LP' and pkdef(r)))
out['gnomad']={'variants':len(V),'constraint':G['gnomad_constraint']}
hc=[v for v in V if v.get('lof')=='HC']; out['gnomad']['hc_lof']=len(hc); out['gnomad']['hc_observed']=sum((v.get('joint') or {}).get('ac',0)>0 for v in hc); out['gnomad']['hc_homozygous']=sum((v.get('joint') or {}).get('homozygote_count',0)>0 for v in hc); out['gnomad']['hc_max_joint_af']=max(af(v) for v in hc)
rows=[]
for r in C:
 v=gm.get((r['CHROM'],int(r['POS']),r['REF'],r['ALT'])); rows.append((cat(r.get('CLNSIG')),v is not None,af(v) if v else None))
for c in ['P/LP','B/LB','VUS']:
 x=[r for r in rows if r[0]==c]; p=[r for r in x if r[1]]; a=[r[2] for r in p if r[2] is not None]
 out.setdefault('overlap',{})[c]={'n':len(x),'present':len(p),'max_af':max(a) if a else None,'median_af':sorted(a)[len(a)//2] if a else None}
pl=[r for r in rows if r[0]=='P/LP']; bl=[r for r in rows if r[0]=='B/LB']; a=sum(r[1] for r in pl);b=len(pl)-a;c=sum(r[1] for r in bl);d=len(bl)-c
out['overlap']['fisher_plp_blb_presence']={'a':a,'b':b,'c':c,'d':d,'odds_ratio':float(fisher_exact([[a,b],[c,d]])[0]),'p':float(fisher_exact([[a,b],[c,d]])[1])}
x=[r[2] for r in pl if r[1] and r[2] is not None]; y=[r[2] for r in bl if r[1] and r[2] is not None]; out['overlap']['mwu_plp_blb_af']={'n_plp':len(x),'n_blb':len(y),'p':float(mannwhitneyu(x,y).pvalue)}
# structures
contacts=json.load(open('/app/data/raw/pdb_mitapivat_contacts.json')); out['pdb']={'ligand_copies':len(contacts),'min_contact_A':min(x['min_distance_A'] for x in contacts),'max_min_contact_A':max(x['min_distance_A'] for x in contacts),'entries':sorted(set(x['entry'] for x in contacts))}
# patent
out['patent']={'pkLR_ec50_uM':[0.0321,0.0234],'pkLR_emax_percent':107.2,'pkm2_ec50_uM':0.3208,'pkm2_emax_percent':55.05,'cd4_ec50_uM':0.311}
json.dump(out,open('/app/analysis/tables/key_results.json','w'),indent=1)
print(json.dumps(out,indent=1))
