import glob, re, pandas as pd, numpy as np, scipy.stats as st

files=sorted(glob.glob('skcm_maf/*.maf.gz'))
frames=[]
for fp in files:
    d=pd.read_csv(fp, sep='\t', comment='#', dtype=str, low_memory=False,
        usecols=lambda c: c in ['Hugo_Symbol','HGVSp_Short','Transcript_ID','Chromosome',
        'Start_Position','Reference_Allele','Tumor_Seq_Allele2','Tumor_Sample_Barcode',
        'Variant_Classification','Protein_position','all_effects'])
    frames.append(d)
maf=pd.concat(frames, ignore_index=True)
maf['patient']=maf.Tumor_Sample_Barcode.str[:12]
n_pat=maf.patient.nunique()

def canonical_effect(row):
    # prefer NM_004333.* consequence recorded inside all_effects (UniProt-canonical numbering)
    ae=row['all_effects'] if isinstance(row['all_effects'],str) else ''
    m=re.search(r'BRAF,[^;]*?(p\.[A-Za-z0-9_*=?]+),[^;]*?NM_004333\.\d', ae)
    if m: return m.group(1)
    # codon-600 remap for the GDC default long transcript (offset +40)
    h=row['HGVSp_Short'] or ''
    if h in ('p.V640E','p.V640M','p.V640G','p.V640R','p.V640D','p.V640A','p.V640L','p.V640='):
        return 'p.V600'+h[-1]
    return h

braf=maf[maf.Hugo_Symbol=='BRAF'].copy()
braf['canon']=braf.apply(canonical_effect, axis=1)
bc=braf.drop_duplicates(subset=['patient','canon'])
braf_pats=set(bc.patient)
print('SKCM patients with WES:', n_pat)
print('BRAF-mutated patients:', len(braf_pats), f'({len(braf_pats)/n_pat*100:.1f}%)')
vc=bc.canon.value_counts()
print('\nTop canonical BRAF variants:'); print(vc.head(12).to_string())

v600e=set(bc[bc.canon=='p.V600E'].patient)
v600k=set(bc[bc.canon=='p.V600K'].patient)
v600_other=set(bc[bc.canon.str.contains(r'p\.V600',na=False)].patient)-v600e-v600k
braf_other=braf_pats-v600e-v600k-v600_other
print('\nV600E: %d (%.1f%%) | V600K: %d (%.1f%%) | other V600: %d | BRAF non-V600: %d'%(
 len(v600e),100*len(v600e)/n_pat, len(v600k),100*len(v600k)/n_pat, len(v600_other), len(braf_other)))
v600_any=v600e|v600k|v600_other
print('any codon-600 missense: %d patients = %.1f%% of BRAF-mutant'%(len(v600_any),100*len(v600_any)/len(braf_pats)))

# hotspot recurrence: patients per canonical codon
bc2=bc.assign(pos=bc.canon.str.extract(r'p\.[A-Za-z*](\d+)')[0])
hot=bc2.dropna(subset=['pos']).groupby('pos').patient.nunique().sort_values(ascending=False)
print('\nTop BRAF codons by patient count:'); print(hot.head(8).to_string())

# background: how often is any other single BRAF codon hit this hard across 467 tumors
print('\nV600E event genomic fingerprint (should be one event):')
e=braf[braf.canon=='p.V600E'].drop_duplicates(subset=['patient'])
print(e[['Chromosome','Start_Position','Reference_Allele','Tumor_Seq_Allele2']].drop_duplicates().to_string(index=False))

# NRAS / NF1 mutual exclusivity
nrasq61=set(maf[(maf.Hugo_Symbol=='NRAS') & maf.all_effects.str.contains('Q61',na=False)].patient)
nf1=set(maf[maf.Hugo_Symbol=='NF1'].patient)
allp=set(maf.patient)
tab=[[len(v600e&nrasq61), len(v600e-nrasq61)],[len(nrasq61-v600e), len(allp-v600e-nrasq61)]]
odds,p=st.fisher_exact(tab)
print('\nNRAS Q61 patients: %d (%.1f%%) | overlap with V600E: %d'%(len(nrasq61),100*len(nrasq61)/n_pat, len(v600e&nrasq61)))
print('Fisher V600E vs NRAS-Q61: OR=%.4f, p=%.2e'%(odds,p))
tab2=[[len(v600e&nf1), len(v600e-nf1)],[len(nf1-v600e), len(allp-v600e-nf1)]]
print('Fisher V600E vs NF1: OR=%.4f, p=%.2e'%st.fisher_exact(tab2))

# MAPK pathway genes recurrently mutated (recurrence across pathway, not just BRAF)
for g in ['NRAS','KRAS','HRAS','NF1','MAP2K1','MAP2K2','MAPK1','RAF1','CRAF']:
    s=set(maf[maf.Hugo_Symbol==g].patient)
    if s: print('%s mutated in %d patients (%.1f%%)'%(g,len(s),100*len(s)/n_pat))
mapk_any=(v600e|v600k|v600_other|braf_other|nrasq61|nf1|set(maf[maf.Hugo_Symbol=='MAP2K1'].patient))
print('patients with >=1 BRAF/NRAS-Q61/NF1/MAP2K1 alteration: %d (%.1f%%)'%(len(mapk_any),100*len(mapk_any)/n_pat))

# burden context
burden=maf.groupby('patient').size()
print('\nper-patient total mutations median %.0f (IQR %.0f-%.0f); V600E patients median %.0f'%(
 burden.median(), burden.quantile(.25), burden.quantile(.75), burden[list(v600e)].median()))

status=pd.DataFrame({'patient':sorted(allp)})
for nm,s in [('BRAF_V600E',v600e),('BRAF_V600K',v600k),('BRAF_V600other',v600_other),
             ('BRAF_other',braf_other),('NRAS_Q61',nrasq61),('NF1_mut',nf1)]:
    status[nm]=status.patient.isin(s)
status.to_csv('skcm_patient_driver_status.csv',index=False)
bc[['patient','canon','Chromosome','Start_Position','Reference_Allele','Tumor_Seq_Allele2']].to_csv('skcm_braf_variants.csv',index=False)
print('\nsaved status table')
