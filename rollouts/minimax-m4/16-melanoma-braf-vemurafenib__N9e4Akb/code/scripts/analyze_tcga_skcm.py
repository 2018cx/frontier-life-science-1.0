import json,re
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.proportion import proportion_confint

calls=pd.read_csv('/app/analysis/data/tcga_skcm_somatic_calls.tsv.gz',sep='\t',low_memory=False)
manifest=json.load(open('/app/analysis/data/gdc_skcm_maf_manifest.json'))
case_rows=[]
for h in manifest:
    for c in h['cases']:
        case_rows.append({'case_id':c['case_id'],'submitter_id':c['submitter_id']})
case=pd.DataFrame(case_rows).drop_duplicates('case_id').sort_values('case_id').reset_index(drop=True)

def effects(row,gene):
    out=[]
    for item in str(row.get('all_effects','')).split(';'):
        fields=item.split(',')
        if len(fields)>2 and fields[0]==gene:
            out.append(fields[2])
    return out

def gene_has(calls,gene,pattern):
    hit=[]
    for cid,g in calls.groupby('case_id'):
        vals=[]
        for s in g['all_effects'].fillna(''):
            vals.extend(effects({'all_effects':s},gene))
        if any(re.fullmatch(pattern,v) for v in vals):
            hit.append(cid)
    return set(hit)

patterns={
 'NRAS_G12':('NRAS',r'p\.G12[ACDEHPSV]'),
 'NRAS_G13':('NRAS',r'p\.G13[ACDEHPSV]'),
 'NRAS_Q61':('NRAS',r'p\.Q61[ACDEHPRSTV]'),
 'KRAS_G12':('KRAS',r'p\.G12[ACDEHPSV]'),
 'KRAS_G13':('KRAS',r'p\.G13[ACDEHPSV]'),
 'KRAS_Q61':('KRAS',r'p\.Q61[ACDEHPRSTV]'),
 'BRAF_K601E':('BRAF',r'p\.K601E'),
}
for label,(gene,pat) in patterns.items():
    case[label]=case.case_id.isin(gene_has(calls,gene,pat))

# Reconstruct BRAF codon 600 from the three reverse-strand genomic bases.
# GRCh38 coding bases c.1798,c.1799,c.1800 map to chr7:140753337,140753336,140753335.
comp=str.maketrans('ACGT','TGCA')
aa={'GTG':'V','GAG':'E','GAA':'E','AAG':'K','ATG':'M','AGG':'R','GGG':'G','GAC':'D',
    'GTC':'V','GTT':'V','GTA':'V'}
codon_rows=[]
site=calls[(calls.Hugo_Symbol=='BRAF') & (calls.Variant_Type=='SNP') &
           (calls.Start_Position.isin([140753335,140753336,140753337]))].copy()
for (cid,barcode),g in site.groupby(['case_id','Tumor_Sample_Barcode']):
    coding_ref=['G','T','G']
    coding_alt=list(coding_ref)
    changes=[]
    for _,r in g.iterrows():
        pos=int(r.Start_Position)
        idx={140753337:0,140753336:1,140753335:2}[pos]
        ref=str(r.Reference_Allele)
        alt=str(r.Tumor_Seq_Allele2)
        if ref not in 'ACGT' or alt not in 'ACGT':
            continue
        coding_ref[idx]=ref.translate(comp)
        coding_alt[idx]=alt.translate(comp)
        changes.append(f'{pos}:{ref}>{alt}')
    ref_codon=''.join(coding_ref); alt_codon=''.join(coding_alt)
    if ref_codon!='GTG':
        continue
    codon_rows.append({'case_id':cid,'Tumor_Sample_Barcode':barcode,'ref_codon':ref_codon,
                       'alt_codon':alt_codon,'aa':aa.get(alt_codon,'?'),'changes':';'.join(sorted(changes))})
codons=pd.DataFrame(codon_rows)
codons.to_csv('/app/analysis/outputs/tcga_skcm_braf_codon600_reconstruction.tsv',sep='\t',index=False)
print('BRAF codon 600 reconstructed samples',len(codons),'cases',codons.case_id.nunique())
print('codon counts',codons.alt_codon.value_counts().to_dict())
print('amino-acid counts',codons.aa.value_counts().to_dict())
# A case is positive for a protein substitution if any profiled tumour sample carries it.
for label,aa_code in [('BRAF_V600E','E'),('BRAF_V600K','K'),('BRAF_V600M','M'),
                      ('BRAF_V600G','G'),('BRAF_V600R','R')]:
    case[label]=case.case_id.isin(set(codons.loc[codons.aa==aa_code,'case_id']))
case['BRAF_V600']=case[['BRAF_V600E','BRAF_V600K','BRAF_V600M','BRAF_V600G','BRAF_V600R']].any(axis=1)
case['NRAS_hotspot']=case[['NRAS_G12','NRAS_G13','NRAS_Q61']].any(axis=1)
case['KRAS_hotspot']=case[['KRAS_G12','KRAS_G13','KRAS_Q61']].any(axis=1)
case['RAS_hotspot']=case[['NRAS_hotspot','KRAS_hotspot']].any(axis=1)
case.to_csv('/app/analysis/outputs/tcga_skcm_case_driver_status.tsv',sep='\t',index=False)

n=len(case); x=int(case.BRAF_V600E.sum()); lo,hi=proportion_confint(x,n,alpha=.05,method='beta')
print(f'COHORT cases={n} true_BRAF_V600E={x} prevalence={x/n:.4f} 95%CI={lo:.4f}-{hi:.4f}')
for col in ['BRAF_V600K','BRAF_V600M','BRAF_V600G','BRAF_V600R','BRAF_K601E','BRAF_V600',
            'NRAS_hotspot','KRAS_hotspot','RAS_hotspot']:
    print(col,int(case[col].sum()),f'{case[col].mean():.4f}')
# The transcript annotation p.V600E appears on one component of the dinucleotide V600K call.
component_e=set(calls.loc[[('p.V600E' in effects(r,'BRAF')) for _,r in calls.iterrows()],'case_id'])
print('component_p.V600E_annotation_cases',len(component_e),'true_V600E_cases',int(case.BRAF_V600E.sum()),
      'annotated_but_V600K',int(sum(case.set_index('case_id').loc[list(component_e),'BRAF_V600K'])))
# Mutual exclusivity of true BRAF V600E and canonical RAS hotspots.
a=int((case.BRAF_V600E & case.RAS_hotspot).sum())
b=int((case.BRAF_V600E & ~case.RAS_hotspot).sum())
c=int((~case.BRAF_V600E & case.RAS_hotspot).sum())
d=int((~case.BRAF_V600E & ~case.RAS_hotspot).sum())
odds,p=fisher_exact([[a,b],[c,d]],alternative='less')
print(f'BRAF_V600E_vs_RAS table [[both={a},BRAF_only={b}],[RAS_only={c},neither={d}]] odds={odds:.6g} one_sided_fisher_p={p:.6g}')
# All BRAF V600 substitutions versus RAS.
a2=int((case.BRAF_V600 & case.RAS_hotspot).sum()); b2=int((case.BRAF_V600 & ~case.RAS_hotspot).sum())
c2=int((~case.BRAF_V600 & case.RAS_hotspot).sum()); d2=int((~case.BRAF_V600 & ~case.RAS_hotspot).sum())
odds2,p2=fisher_exact([[a2,b2],[c2,d2]],alternative='less')
print(f'BRAF_V600_any_vs_RAS table [[both={a2},BRAF_only={b2}],[RAS_only={c2},neither={d2}]] odds={odds2:.6g} one_sided_fisher_p={p2:.6g}')
print('NRAS/KRAS overlap',int((case.NRAS_hotspot & case.KRAS_hotspot).sum()))
# True V600E read support: retain the c.1799T>A component only in samples reconstructed as E.
true_e=set(codons.loc[codons.aa=='E','Tumor_Sample_Barcode'])
v=calls[(calls.Hugo_Symbol=='BRAF') & (calls.Start_Position==140753336) &
        (calls.Reference_Allele=='A') & (calls.Tumor_Seq_Allele2=='T') &
        (calls.Tumor_Sample_Barcode.isin(true_e))].copy()
for col in ['t_alt_count','t_ref_count','t_depth','n_alt_count','n_ref_count','n_depth']:
    v[col]=pd.to_numeric(v[col],errors='coerce')
v['t_vaf']=v.t_alt_count/(v.t_alt_count+v.t_ref_count)
v.to_csv('/app/analysis/outputs/tcga_skcm_braf_v600e_calls.tsv',sep='\t',index=False)
print(f'true_BRAF_V600E calls={len(v)} unique_cases={v.case_id.nunique()} median_tumor_depth={v.t_depth.median():.0f} median_tumor_VAF={v.t_vaf.median():.4f} VAF_IQR={v.t_vaf.quantile(.25):.4f}-{v.t_vaf.quantile(.75):.4f}')
print('normal_alt_nonzero',int((v.n_alt_count.fillna(0)>0).sum()),'median_normal_depth',v.n_depth.median())
print('caller_counts',v.callers.value_counts().to_dict())
print(v[['Chromosome','Start_Position','Reference_Allele','Tumor_Seq_Allele2']].value_counts().to_string())
