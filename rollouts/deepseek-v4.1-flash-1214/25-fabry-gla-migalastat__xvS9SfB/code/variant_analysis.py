#!/usr/bin/env python3
import json,re,collections,math
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu
from Bio.PDB import PDBParser
D=json.load(open('/app/analysis/clinvar_esummary_gla.json'))
U=json.load(open('/app/analysis/uniprot_P06280.json'))
SR=json.load(open('/app/analysis/gla_structure_results.json'))
G=json.load(open('/app/analysis/gnomad_region_variants.json'))['data']['region']['variants']
GC=json.load(open('/app/analysis/gnomad_api_constraint.json'))['data']['gene']['gnomad_constraint']
seq=U['sequence']['value']
three={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V','Ter':'*'}

def is_fabry(v):
    return any('fabry disease' in (t.get('trait_name','') or '').lower() for t in v.get('germline_classification',{}).get('trait_set',[]))
def bucket(desc):
    d=(desc or '').lower().strip()
    if d in ('pathogenic','likely pathogenic','pathogenic/likely pathogenic'): return 'P/LP'
    if d in ('benign','likely benign','benign/likely benign'): return 'B/LB'
    if d=='uncertain significance': return 'VUS'
    if 'conflicting' in d: return 'conflicting'
    return 'other'

def consequence(v):
    title=v.get('title','')
    ml=set(v.get('molecular_consequence_list',[]))
    obj=v.get('obj_type','').lower()
    # An overlapping antisense transcript causes intronic GLA variants to carry
    # RPL36A-HNRNPH2 protein consequences; use the GLA title first.
    cpart=None
    m=re.search(r'NM_000169(?:\.\d+)?\(GLA\):(c\.[^x]+)',title)
    if m: cpart=m.group(1)
    ppart=None
    pm=re.search(r'\(p\.([^)]+)\)',title)
    if pm: ppart=pm.group(1)
    if 'copy number' in obj or obj in ('deletion','duplication','insertion') and not cpart:
        return 'CNV/large'
    if ppart:
        if 'fs' in ppart: return 'frameshift'
        if 'Ter' in ppart or '*' in ppart: return 'nonsense'
        if '=' in ppart: return 'synonymous'
        simple=re.match(r'^([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$',ppart)
        if simple: return 'missense'
        if any(x in ppart for x in ('del','dup','ins')): return 'inframe indel'
        if ppart.startswith('Met1'): return 'initiator/other'
    if cpart:
        im=re.match(r'c\.(\d+)([+-])(\d+)',cpart)
        if im:
            off=int(im.group(3)); return 'splice' if off<=2 else 'intron'
        if cpart.startswith(('c.-','c.*')): return 'UTR'
    if 'splice donor variant' in ml or 'splice acceptor variant' in ml: return 'splice'
    if 'frameshift variant' in ml: return 'frameshift'
    if 'nonsense variant' in ml or 'nonsense' in ml: return 'nonsense'
    if 'missense variant' in ml: return 'missense'
    if any(x in ml for x in ('inframe insertion','inframe deletion','inframe_indel')): return 'inframe indel'
    if 'synonymous variant' in ml: return 'synonymous'
    if 'copy number loss' in ml or 'copy number gain' in ml: return 'CNV/large'
    if 'intron variant' in ml: return 'intron'
    return v.get('obj_type','other')

def parse_missense(v):
    title=v.get('title','')
    m=re.search(r'NM_000169(?:\.\d+)?(?:\(GLA\))?:[^\s]+?\s+\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)',title)
    if not m: return None
    ref,pos,alt=m.groups(); pos=int(pos)
    if ref not in three or alt not in three: return None
    return pos,three[ref],three[alt]

# variant counts, deduplicated by SPDI/title when possible
records={}
for uid,v in D.items():
    if not is_fabry(v): continue
    key=None
    vs=v.get('variation_set') or []
    if vs: key=vs[0].get('canonical_spdi') or vs[0].get('variation_name')
    key=key or v.get('accession')
    # If multiple records share exact sequence change, keep most recent evaluated date and maximum submitters/supporting RCVs
    cls=v.get('germline_classification',{})
    rec={'uid':uid,'accession':v.get('accession'),'title':v.get('title'),'classification':cls.get('description',''),
         'class':bucket(cls.get('description','')),'review':cls.get('review_status',''),'last_evaluated':cls.get('last_evaluated',''),
         'type':consequence(v),'obj_type':v.get('obj_type'),'spdi':vs[0].get('canonical_spdi') if vs else '',
         'rcv_count':len(v.get('supporting_submissions',{}).get('rcv',[])),
         'scv_count':len(v.get('supporting_submissions',{}).get('scv',[])),'v':v}
    if key not in records or rec['last_evaluated']>records[key]['last_evaluated']:
        records[key]=rec
R=list(records.values())
print('Fabry-trait unique records',len(R),'from',sum(is_fabry(v) for v in D.values()))
print('class',collections.Counter(r['class'] for r in R))
print('class x broad consequence')
for c in ['P/LP','VUS','B/LB','conflicting','other']:
 print(c,collections.Counter(r['type'] for r in R if r['class']==c))

# gnomAD index
gi={x['variant_id']:x for x in G}
def spdi_id(r):
    s=r.get('spdi','')
    m=re.match(r'NC_000023\.11:(\d+):([ACGT]+):([ACGT]+)$',s)
    if not m: return None
    p,ref,alt=m.groups()
    if len(ref)==1 and len(alt)==1: return f'X-{int(p)+1}-{ref}-{alt}'
    return None

# coding SNV comparison
def coding_snv(r):
    vid=spdi_id(r)
    if not vid: return False
    return r['type'] in ('missense','nonsense','frameshift','splice','synonymous','inframe indel')
rows=[]
for r in R:
    if not coding_snv(r): continue
    vid=spdi_id(r); g=gi.get(vid)
    ac=g['joint']['ac'] if g and g.get('joint') else 0
    an=g['joint']['an'] if g and g.get('joint') else 0
    rows.append({'class':r['class'],'type':r['type'],'vid':vid,'ac':ac,'an':an,'af':ac/an if an else 0,'present':g is not None,'title':r['title']})
print('\nCoding SNV overlap with gnomAD joint')
comp={}
for cls in ['P/LP','VUS','B/LB']:
 rr=[x for x in rows if x['class']==cls]
 comp[cls]={'n':len(rr),'in_region':sum(x['present'] for x in rr),'ac_gt0':sum(x['ac']>0 for x in rr),
            'max_af':max([x['af'] for x in rr],default=0),'median_af':float(np.median([x['af'] for x in rr])) if rr else None}
 print(cls,comp[cls])
# fisher P/LP vs benign and VUS, any AC>0
for other in ['B/LB','VUS']:
 a=[x['ac']>0 for x in rows if x['class']=='P/LP']; b=[x['ac']>0 for x in rows if x['class']==other]
 if a and b: print('Fisher AC>0 P/LP vs',other,fisher_exact([[sum(a),len(a)-sum(a)],[sum(b),len(b)-sum(b)]]))

# site-level gnomAD tallies
cons=collections.Counter(x['consequence'] for x in G)
ptv={'stop_gained','frameshift_variant','splice_acceptor_variant','splice_donor_variant','start_lost'}
ptvrows=[x for x in G if x['consequence'] in ptv]
missrows=[x for x in G if x['consequence']=='missense_variant']
def site_summary(xs):
 ac=np.array([x['joint']['ac'] for x in xs]); an=np.array([x['joint']['an'] for x in xs]); af=ac/an
 return {'sites':len(xs),'sites_ac_gt0':int((ac>0).sum()),'sum_ac':int(ac.sum()),'max_af':float(af.max()) if len(af) else None,'median_an':float(np.median(an)) if len(an) else None}
print('gnomAD PTV',site_summary(ptvrows),'missense',site_summary(missrows))

# Structure annotation for simple missense
P=PDBParser(QUIET=True); S=P.get_structure('3S5Y','/app/analysis/3S5Y.pdb'); chain=S[0]['A']
prot={r.id[1]:r for r in chain if r.id[0]==' ' and r.resname!='HOH'}; lig=[r for r in chain if r.resname=='DGJ'][0]
lc=np.array([a.coord for a in lig if a.element!='H'])
pdist={}
for n,r in prot.items():
    co=np.array([a.coord for a in r if a.element!='H' and a.get_altloc() in (' ','A')])
    pdist[n]=float(np.min(np.linalg.norm(co[:,None,:]-lc[None,:,:],axis=2)))
sasa=SR['structures']['3S5Y']['residue_SASA']
# UniProt features
features=[]
for f in U['features']:
    if f['type'] in ('Active site','Binding site','Disulfide bond'):
        features.append((f['type'],f['location']['start']['value'],f['location']['end']['value'],f.get('description','')))

miss=[]
for r in R:
    m=parse_missense(r)
    if not m or r['type']!='missense': continue
    pos,ref,alt=m
    ok=1<=pos<=len(seq) and seq[pos-1]==ref and ref!=alt
    d=pdist.get(pos)
    a=sasa.get(str(pos)) if str(pos) in sasa else sasa.get(pos)
    ov=[]
    for typ,a0,b0,desc in features:
        if a0<=pos<=b0: ov.append(f'{typ}:{a0}-{b0}'+(':'+desc if desc else ''))
    vv=r['v']; g=gi.get(spdi_id(r) or '')
    miss.append({'uid':r['uid'],'title':r['title'],'class':r['class'],'position':pos,'ref':ref,'alt':alt,'ref_matches_UniProt':ok,
                 'min_distance_to_DGJ':d,'contact_le4':d is not None and d<=4.0,'pocket_le12':d is not None and d<=12.0,
                 'SASA_holo':a,'feature_overlap':ov,'gnomAD_AC':g['joint']['ac'] if g else 0,'gnomAD_present':g is not None,
                 'gnomAD_AF':(g['joint']['ac']/g['joint']['an']) if g and g['joint']['an'] else 0})
# unique variants? rows already unique SPDI; different DNAs can same aa. keep variants and positions separately
print('\nMissense parsed',len(miss),'ref-match',sum(x['ref_matches_UniProt'] for x in miss))
for cls in ['P/LP','VUS','B/LB']:
 rr=[x for x in miss if x['class']==cls]
 print(cls,'n',len(rr),'positions',len(set(x['position'] for x in rr)),
       'contact4',sum(x['contact_le4'] for x in rr),'pocket12',sum(x['pocket_le12'] for x in rr),
       'median_distance',float(np.median([x['min_distance_to_DGJ'] for x in rr if x['min_distance_to_DGJ'] is not None])) if any(x['min_distance_to_DGJ'] is not None for x in rr) else None,
       'median_SASA',float(np.median([x['SASA_holo'] for x in rr if x['SASA_holo'] is not None])) if rr else None)
# fisher for pocket12 P/LP vs VUS/BLB
for other in ['VUS','B/LB']:
 a=[x['pocket_le12'] for x in miss if x['class']=='P/LP']; b=[x['pocket_le12'] for x in miss if x['class']==other]
 if a and b: print('Fisher pocket12 P/LP vs',other,fisher_exact([[sum(a),len(a)-sum(a)],[sum(b),len(b)-sum(b)]]))
# P/LP hotspot positions and proximity counts
plp=[x for x in miss if x['class']=='P/LP']
print('P/LP missense position range',min(x['position'] for x in plp),max(x['position'] for x in plp))
print('P/LP recurrent positions',[(p,n) for p,n in collections.Counter(x['position'] for x in plp).most_common(15) if n>1])
print('P/LP feature overlap counts',collections.Counter(f.split(':')[0] for x in plp for f in x['feature_overlap']))
print('P/LP closest 25 variants')
for x in sorted([z for z in plp if z['min_distance_to_DGJ'] is not None],key=lambda z:z['min_distance_to_DGJ'])[:25]:
 print(x['position'],x['ref']+str(x['position'])+x['alt'],round(x['min_distance_to_DGJ'],2),x['SASA_holo'],x['gnomAD_AC'],x['title'])
print('P/LP gnomAD coding missense AC>0')
for x in sorted([z for z in plp if z['gnomAD_AC']>0],key=lambda z:-z['gnomAD_AF'])[:20]: print(x['position'],x['gnomAD_AC'],x['gnomAD_AF'],x['title'])

# Comparisons at structurally evaluated variants and unique positions
ev={cls:[x for x in miss if x['class']==cls and x['min_distance_to_DGJ'] is not None] for cls in ['P/LP','VUS','B/LB']}
comparisons={}
for cls,rr in ev.items(): comparisons[cls]={'n_variants':len(rr),'contact_le4':sum(x['contact_le4'] for x in rr),'pocket_le12':sum(x['pocket_le12'] for x in rr),'median_SASA':float(np.median([x['SASA_holo'] for x in rr]))}
# Fisher tests on unique residue positions (P/LP precedent over VUS at shared positions)
posclasses={}
for x in miss:
    if x['min_distance_to_DGJ'] is None: continue
    posclasses.setdefault(x['position'],set()).add(x['class'])
feat_by_pos={}
for x in miss:
    if x['min_distance_to_DGJ'] is not None: feat_by_pos[x['position']]=x
plppos=[p for p,c in posclasses.items() if 'P/LP' in c]; vuspos=[p for p,c in posclasses.items() if 'P/LP' not in c and 'VUS' in c]
position_comparison={'P/LP_positions':len(plppos),'VUS_only_positions':len(vuspos)}
for feat in ['contact_le4','pocket_le12']:
    a=sum(feat_by_pos[p][feat] for p in plppos); b=sum(feat_by_pos[p][feat] for p in vuspos)
    position_comparison[feat]={'P/LP':[a,len(plppos)],'VUS_only':[b,len(vuspos)],'odds_ratio':float(fisher_exact([[a,len(plppos)-a],[b,len(vuspos)-b]])[0]),'fisher_p':float(fisher_exact([[a,len(plppos)-a],[b,len(vuspos)-b]])[1])}
# feature counts at PLP positions
plp_pos_feat=collections.Counter(f.split(':')[0] for p in plppos for f in feat_by_pos[p]['feature_overlap'])

out={'unique_fabry_records':len(R),'class_counts':dict(collections.Counter(r['class'] for r in R)),
     'class_by_consequence':{c:dict(collections.Counter(r['type'] for r in R if r['class']==c)) for c in ['P/LP','VUS','B/LB','conflicting','other']},
     'gnomad_constraint':GC,'gnomad_site_counts':dict(cons),'gnomad_ptv':site_summary(ptvrows),'gnomad_missense':site_summary(missrows),
     'coding_snv_comparison':comp,'structurally_evaluable_missense':comparisons,'unique_position_comparison':position_comparison,'PLP_position_feature_counts':dict(plp_pos_feat),'missense_rows':miss}
json.dump(out,open('/app/analysis/variant_analysis_results.json','w'),indent=2)
print('STRUCT EVALUABLE',json.dumps(comparisons)); print('UNIQUE POSITION COMPARISON',json.dumps(position_comparison)); print('PLP POSITION FEATURE COUNTS',plp_pos_feat)
