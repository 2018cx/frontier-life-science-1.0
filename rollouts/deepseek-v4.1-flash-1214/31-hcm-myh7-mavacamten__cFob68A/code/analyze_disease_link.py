#!/usr/bin/env python3
"""Human MYH7 evidence for a hypertrophic cardiomyopathy link.

Inputs are raw/near-raw records downloaded from UniProt, GTEx v8, gnomAD v4.1,
ClinVar ESummary, and gnomAD's MYH7 variant GraphQL record. All counts,
statistics, and enrichments below are recomputed in this script.
"""
import csv, gzip, json, math, re, statistics, collections
from scipy.stats import fisher_exact

RESULTS={}

# ---------- UniProt domain coordinates and sequence ----------
u=json.load(open('/app/data/raw/uniprot_P12883.json'))
seq=u['sequence']['value']
features=u['features']
motor=next(f for f in features if f['type']=='Domain' and f.get('description')=='Myosin motor')
motor_start,motor_end=motor['location']['start']['value'],motor['location']['end']['value']
coil=next(f for f in features if f['type']=='Coiled coil')
tail_start=coil['location']['start']['value']
#if no explicit lever annotation, define 779..838 as between motor end and coiled-coil start
lever_start=motor_end+1; lever_end=tail_start-1
actin_regions=[]
for f in features:
    if f['type']=='Region' and f.get('description')=='Actin-binding':
        actin_regions.append((f['location']['start']['value'],f['location']['end']['value']))
RESULTS['uniprot']={
 'accession':u['primaryAccession'],'gene':u['genes'][0]['geneName']['value'],
 'length':len(seq),'motor':[motor_start,motor_end],'lever_defined':[lever_start,lever_end],
 'coiled_coil_tail_start':tail_start,'actin_binding_regions':actin_regions}
print('UNIPROT',RESULTS['uniprot'])

# ---------- GTEx v8 median expression ----------
with gzip.open('/app/data/raw/gtex_v8_gene_median_tpm.gct.gz','rt') as f:
    f.readline(); dims=f.readline()
    r=csv.reader(f,delimiter='\t'); header=next(r); tissues=header[2:]
    gtex_rows=list(r)
myrow=next(x for x in gtex_rows if x[0].split('.')[0]=='ENSG00000092054')
tpm={t:float(x) for t,x in zip(tissues,myrow[2:])}
lv=tpm['Heart - Left Ventricle']; at=tpm['Heart - Atrial Appendage']; sk=tpm['Muscle - Skeletal']
nonmuscle=[v for t,v in tpm.items() if t not in ('Heart - Left Ventricle','Heart - Atrial Appendage','Muscle - Skeletal')]
lv_values=[float(x[2+tissues.index('Heart - Left Ventricle')]) for x in gtex_rows]
lv_rank=1+sum(v>lv for v in lv_values)
RESULTS['gtex']={
 'ensembl_id':myrow[0],'symbol':myrow[1],'n_tissues':len(tissues),
 'left_ventricle_tpm':lv,'atrial_appendage_tpm':at,
 'skeletal_muscle_tpm':sk,'max_nonmuscle_tpm':max(nonmuscle),
 'lv_to_max_nonmuscle_ratio':lv/max(nonmuscle),'lv_to_skeletal_ratio':lv/sk,
 'lv_rank_among_genes':lv_rank,'n_genes':len(gtex_rows),
 'lv_percentile_from_top':100*lv_rank/len(gtex_rows),
 'top5_tissues':sorted(tpm.items(),key=lambda z:-z[1])[:5]}
print('GTEX',RESULTS['gtex'])

# ---------- gnomAD v4.1 constraint ----------
with open('/app/data/raw/gnomad_v4.1_constraint.tsv') as f:
    const=list(csv.DictReader(f,delimiter='\t'))
# MANE/RefSeq and MANE/Ensembl rows duplicate a gene; retain one per gene.
canon=[]; seen=set()
for x in const:
    if x.get('canonical')=='true' and x.get('mane_select')=='true' and x['gene'] not in seen:
        canon.append(x);seen.add(x['gene'])
myc=next(x for x in canon if x['gene']=='MYH7')
def fnum(x):
    try:return float(x)
    except:return None
elig=[x for x in canon if (fnum(x.get('mis.exp')) or 0)>=100]
myoe=float(myc['mis.oe']); myz=float(myc['mis.z_score'])
RESULTS['gnomad_constraint']={
 'transcript':myc['transcript'],'mis_obs':int(float(myc['mis.obs'])),'mis_exp':float(myc['mis.exp']),
 'mis_oe':myoe,'mis_oe_lower_percent':100*sum(float(x['mis.oe'])<=myoe for x in elig)/len(elig),
 'mis_z':myz,'mis_z_higher_percent':100*sum(float(x['mis.z_score'])>=myz for x in elig)/len(elig),
 'syn_oe':float(myc['syn.oe']),'syn_z':float(myc['syn.z_score']),
 'lof_oe':float(myc['lof.oe']),'lof_z':float(myc['lof.z_score']),
 'eligible_canonical_mis_exp_ge_100':len(elig)}
print('GNOMAD_CONSTRAINT',RESULTS['gnomad_constraint'])

# ---------- ClinVar MYH7 ESummary ----------
records=[]
for line in open('/app/data/raw/clinvar_myh7_esummaries.jsonl'):
    d=json.loads(line)['record']; gc=d.get('germline_classification') or {}
    desc=(gc.get('description') or '').strip()
    traits=[t.get('trait_name','') for t in (gc.get('trait_set') or [])]
    trait_text='; '.join(traits)
    hcm=bool(re.search(r'hypertrophic cardiomyopathy',trait_text,re.I))
    if desc in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'): cls='PLP'
    elif desc in ('Benign','Likely benign','Benign/Likely benign'): cls='BLB'
    elif desc=='Uncertain significance' or desc.startswith('Uncertain significance/') or desc.startswith('VUS'): cls='VUS'
    elif 'onflicting' in desc: cls='conflicting'
    else: cls='other'
    cons=';'.join(d.get('molecular_consequence_list') or [])
    m=re.match(r'([A-Z*])(\d+)',d.get('protein_change') or '')
    pos=int(m.group(2)) if m else None
    title=d.get('title','')
    review=(gc.get('review_status') or '')
    rec=dict(accession=d.get('accession'),desc=desc,cls=cls,traits=traits,trait_text=trait_text,
             hcm=hcm,canonical=('NM_000257.4' in title),missense=('missense variant' in cons),
             cons=cons,pos=pos,protein_change=d.get('protein_change') or '',review=review,
             spdi=((d.get('variation_set') or [{}])[0].get('canonical_spdi','') or ''))
    records.append(rec)
cls_counts=collections.Counter(x['cls'] for x in records)
hcm_counts=collections.Counter(x['cls'] for x in records if x['hcm'])
canon_hcm_counts=collections.Counter(x['cls'] for x in records if x['hcm'] and x['canonical'])
RESULTS['clinvar']={
 'records':len(records),'canonical_NM_000257_4':sum(x['canonical'] for x in records),
 'hcm_tagged_records':sum(x['hcm'] for x in records),'classification_counts_all':dict(cls_counts),
 'classification_counts_hcm':dict(hcm_counts),'classification_counts_canonical_hcm':dict(canon_hcm_counts),
 'hcm_PLP':hcm_counts['PLP'],'hcm_BLB':hcm_counts['BLB'],'hcm_VUS':hcm_counts['VUS'],
 'hcm_conflicting':hcm_counts['conflicting']}
print('CLINVAR_COUNTS',RESULTS['clinvar'])

# Consequence and pleiotropy among HCM P/LP
hcm_plp=[x for x in records if x['hcm'] and x['cls']=='PLP']
RESULTS['clinvar']['hcm_PLP_missense_any_consequence']=sum(x['missense'] for x in hcm_plp)
plp_traits=' '.join(x['trait_text'] for x in hcm_plp)
RESULTS['clinvar']['hcm_PLP_also_DCM']=sum(bool(re.search(r'dilated cardiomyopathy',x['trait_text'],re.I)) for x in hcm_plp)
RESULTS['clinvar']['hcm_PLP_also_skeletal_myopathy']=sum(bool(re.search(r'(storage|skeletal|fiber type) myopathy|MYH7-related skeletal',x['trait_text'],re.I)) for x in hcm_plp)
RESULTS['clinvar']['hcm_PLP_also_LVNC']=sum(bool(re.search(r'noncompaction|non-compaction',x['trait_text'],re.I)) for x in hcm_plp)

# Domain concentration in reliably reviewed missense calls vs HCM VUS.
strong_reviews={'reviewed by expert panel','criteria provided, multiple submitters, no conflicts'}
def domain(pos):
    if pos is None:return None
    if motor_start<=pos<=motor_end:return 'motor'
    if lever_start<=pos<=lever_end:return 'lever'
    if pos>=tail_start:return 'tail'
    return 'Nterm'
def dc(rows):
    c=collections.Counter(domain(x['pos']) for x in rows if x['pos'])
    return {k:c[k] for k in ['motor','lever','tail','Nterm']}
strong=[x for x in hcm_plp if x['canonical'] and x['missense'] and x['review'] in strong_reviews]
vus=[x for x in records if x['hcm'] and x['canonical'] and x['missense'] and x['cls']=='VUS']
all_hcm_plp_mis=[x for x in hcm_plp if x['canonical'] and x['missense']]
sc=dc(strong);vc=dc(vus);ac=dc(all_hcm_plp_mis)
table=[[sc['motor'],sum(sc[k] for k in ['lever','tail','Nterm'])],
       [vc['motor'],sum(vc[k] for k in ['lever','tail','Nterm'])]]
orval,pval=fisher_exact(table)
RESULTS['clinvar']['domain_missense']={
 'all_HCM_PLP':ac,'strong_review_HCM_PLP':sc,'strong_review_n':len(strong),
 'HCM_VUS':vc,'strong_PLP_vs_VUS_motor_OR':orval,'fisher_p':pval,
 'strong_PLP_motor_fraction':sc['motor']/len(strong)}
print('DOMAIN',RESULTS['clinvar']['domain_missense'])

# Exact population-frequency consistency for canonical HCM SNVs.
gv=json.load(open('/app/data/raw/gnomad_myh7_variants.json'))['data']['gene']['variants']
gmap={(v['pos'],v['ref'],v['alt']):(v.get('joint') or {}) for v in gv if len(v['ref'])==len(v['alt'])==1}
def snv_join(rows):
    total=0; found=[]; acs=[]
    for x in rows:
        if not x['canonical']:continue
        mt=re.match(r'NC_000014\.9:(\d+):([^:]+):([^:]+)$',x['spdi'])
        if not mt or len(mt.group(2))!=1 or len(mt.group(3))!=1:continue
        total+=1
        hit=gmap.get((int(mt.group(1))+1,mt.group(2),mt.group(3)))
        if hit is not None:
            found.append(hit);acs.append(hit.get('ac') or 0)
    return {'total_SNVs':total,'found_in_gnomAD_v4':len(found),'found_fraction':len(found)/total if total else None,
            'AC_ge_10':sum(a>=10 for a in acs),'AC_ge_100':sum(a>=100 for a in acs),
            'median_AC_when_found':statistics.median(acs) if acs else None,'max_AC':max(acs) if acs else None}
hcm_plp_snv=snv_join([x for x in records if x['hcm'] and x['cls']=='PLP'])
hcm_blb_snv=snv_join([x for x in records if x['hcm'] and x['cls']=='BLB'])
hcm_vus_snv=snv_join([x for x in records if x['hcm'] and x['cls']=='VUS'])
table2=[[hcm_plp_snv['found_in_gnomAD_v4'],hcm_plp_snv['total_SNVs']-hcm_plp_snv['found_in_gnomAD_v4']],
        [hcm_blb_snv['found_in_gnomAD_v4'],hcm_blb_snv['total_SNVs']-hcm_blb_snv['found_in_gnomAD_v4']]]
or2,p2=fisher_exact(table2)
RESULTS['clinvar']['gnomAD_SNV_consistency']={
 'HCM_PLP':hcm_plp_snv,'HCM_BLB':hcm_blb_snv,'HCM_VUS':hcm_vus_snv,
 'PLP_vs_BLB_presence_OR':or2,'fisher_p':p2,
 'caveat':'ClinVar classification and the frequency comparison are not independent because allele frequency informs classification.'}
print('GNOMAD_CLINVAR',RESULTS['clinvar']['gnomAD_SNV_consistency'])

with open('/app/analysis/results_disease_link.json','w') as f: json.dump(RESULTS,f,indent=2)
