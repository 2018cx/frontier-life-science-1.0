import gzip, glob, os, pandas as pd, numpy as np

cols = ['Hugo_Symbol','Variant_Classification','Variant_Type','Tumor_Sample_Barcode',
        'HGVSc','HGVSp_Short','Protein_position','One_Consequence','case_id','Chromosome',
        'Start_Position','Reference_Allele','Tumor_Seq_Allele2']
frames=[]
files=sorted(glob.glob('skcm_maf/*.maf.gz'))
for i,fp in enumerate(files):
    df=pd.read_csv(fp, sep='\t', comment='#', dtype=str, low_memory=False, usecols=lambda c: c in cols)
    frames.append(df)
maf=pd.concat(frames, ignore_index=True)
maf.to_csv('skcm_all_mutations.csv.gz', index=False, compression='gzip')
print('total mutation rows:', len(maf), '| unique cases:', maf.case_id.nunique())

# tumor sample barcode -> patient; one MAF per aliquot but dedupe at case level
def patient(b): return b[:12]
maf['patient']=maf.Tumor_Sample_Barcode.map(patient)
n_pat=maf.patient.nunique()
print('unique patients (TCGA barcodes):', n_pat)

braf=maf[maf.Hugo_Symbol=='BRAF'].copy()
braf['aa']=braf.HGVSp_Short.str.extract(r'p\.([A-Za-z*0-9_?]+)')
# case-level dedupe (some cases have multiple aliquots)
braf_case=braf.drop_duplicates(subset=['patient','HGVSp_Short'])
print('\n-- BRAF-mutated patients:', braf_case.patient.nunique(), '/', n_pat)
vc=braf_case.HGVSp_Short.value_counts()
print(vc.head(15).to_string())

v600e=set(braf_case[braf_case.HGVSp_Short=='p.V600E'].patient)
v600k=set(braf_case[braf_case.HGVSp_Short=='p.V600K'].patient)
v600_other=set(braf_case[braf_case.HGVSp_Short.str.contains('V600', na=False)].patient)-v600e-v600k
braf_other=set(braf_case.patient)-v600e-v600k-v600_other
print('\nV600E patients:', len(v600e), f'({len(v600e)/n_pat*100:.1f}% of', n_pat,')')
print('V600K:', len(v600k), '| V600 other:', len(v600_other), '| BRAF non-V600:', len(braf_other))

# hotspot: distinct patients per BRAF protein position
pos=braf_case.assign(pos=braf_case.Protein_position.str.extract(r'^(\d+)')[0])
hot=pos.dropna(subset=['pos']).groupby('pos').patient.nunique().sort_values(ascending=False)
print('\nTop BRAF mutated positions (patients):'); print(hot.head(10).to_string())
codon600=hot.get('600',0)
print('fraction of BRAF-mutant patients hit at codon 600:', f'{codon600/braf_case.patient.nunique()*100:.1f}%')

# mutual exclusivity with NRAS Q61 and NF1
def gene_patients(gene):
    g=maf[maf.Hugo_Symbol==gene].drop_duplicates(subset=['patient','HGVSp_Short'])
    return set(g.patient)
nras=gene_patients('NRAS'); nrasq61=set(maf[(maf.Hugo_Symbol=='NRAS') & maf.HGVSp_Short.str.contains('Q61',na=False)].patient)
nf1=gene_patients('NF1')
braf_any=set(braf_case.patient)
print('\nNRAS any:', len(nras), '| NRAS Q61:', len(nrasq61), '| NF1 mut:', len(nf1))
both=braf_any & nrasq61
print('BRAF & NRAS-Q61 co-mutated patients:', len(both))
import scipy.stats as st
table=[[len(braf_any & nrasq61), len(braf_any - nrasq61)],
       [len(nrasq61 - braf_any), len(set(maf.patient)-braf_any-nrasq61)]]
odds,p=st.fisher_exact(table)
print('Fisher BRAF-any vs NRAS-Q61 odds=%.4f p=%.2e'%(odds,p))

# mutation burden per patient distribution (context)
burden=maf.groupby('patient').size()
print('\nper-patient mutation count: median %.0f, p10 %.0f, p90 %.0f'%(burden.median(), burden.quantile(.1), burden.quantile(.9)))
# variant classes of V600E
v=braf_case[braf_case.HGVSp_Short=='p.V600E'][['Variant_Classification','Reference_Allele','Tumor_Seq_Allele2','HGVSc']].drop_duplicates()
print('\nV600E allele details:'); print(v.head().to_string())

# save per-patient driver status
status=pd.DataFrame({'patient':sorted(set(maf.patient))})
status['BRAF_V600E']=status.patient.isin(v600e)
status['BRAF_V600K']=status.patient.isin(v600k)
status['BRAF_V600other']=status.patient.isin(v600_other)
status['BRAF_other']=status.patient.isin(braf_other)
status['NRAS_Q61']=status.patient.isin(nrasq61)
status['NF1_mut']=status.patient.isin(nf1)
status.to_csv('skcm_patient_driver_status.csv', index=False)
print('\nsaved skcm_patient_driver_status.csv rows:', len(status))
