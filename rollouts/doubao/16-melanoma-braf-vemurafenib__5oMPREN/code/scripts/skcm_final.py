import glob, re, pandas as pd, scipy.stats as st

files=sorted(glob.glob('skcm_maf/*.maf.gz'))
frames=[]
for fp in files:
    d=pd.read_csv(fp, sep='\t', comment='#', dtype=str, low_memory=False,
        usecols=lambda c: c in ['Hugo_Symbol','HGVSp_Short','Chromosome','Start_Position',
        'Reference_Allele','Tumor_Seq_Allele2','Tumor_Sample_Barcode',
        'Variant_Classification','all_effects'])
    frames.append(d)
maf=pd.concat(frames, ignore_index=True)
maf['patient']=maf.Tumor_Sample_Barcode.str[:12]
n_pat=maf.patient.nunique()
braf=maf[maf.Hugo_Symbol=='BRAF'].copy()

def canon(row):
    ae=row.all_effects if isinstance(row.all_effects,str) else ''
    m=re.search(r'(p\.[A-Za-z0-9_*=?]+),[^;]*?NM_004333\.\d', ae)
    return m.group(1) if m else row.HGVSp_Short
braf['canon']=braf.apply(canon, axis=1)
braf_uniq=braf.drop_duplicates(subset=['patient','Start_Position','Tumor_Seq_Allele2'])

# codon-600 genomic events
e1=braf_uniq[(braf_uniq.Start_Position=='140753336') & (braf_uniq.Tumor_Seq_Allele2=='T')].patient
e2=braf_uniq[(braf_uniq.Start_Position=='140753337') & (braf_uniq.Tumor_Seq_Allele2=='T')].patient
v600k=set(e1)&set(e2)        # both adjacent SNVs on BRAF = GTG->AAG = p.V600K
v600e=set(e1)-v600k          # 140753336 A>T alone = p.V600E
v600m=set(e2)-v600k          # 140753337 C>T alone = p.V600M (c.1798G>A)
v600_other=(set(braf_uniq[braf_uniq.canon.str.contains(r'p\.V600',na=False)].patient)-v600e-v600k-v600m)|v600m
braf_any=set(braf_uniq.patient)
braf_other=braf_any-v600e-v600k-v600_other

print('SKCM WES patients:', n_pat)
print('BRAF-mutant: %d (%.1f%%)'%(len(braf_any),100*len(braf_any)/n_pat))
print('V600E: %d (%.1f%%) | V600K (two-SNP MNV): %d (%.1f%%) | other V600: %d | non-V600 BRAF: %d'%(
 len(v600e),100*len(v600e)/n_pat, len(v600k),100*len(v600k)/n_pat, len(v600_other), len(braf_other)))
v600_any=v600e|v600k|v600_other
print('codon-600 mutations: %d = %.1f%% of BRAF-mutant tumors'%(len(v600_any),100*len(v600_any)/len(braf_any)))
print('other V600 labels:', braf_uniq[braf_uniq.patient.isin(v600_other)].canon.value_counts().to_dict())
print('non-V600 BRAF labels:', braf_uniq[braf_uniq.patient.isin(braf_other)].canon.value_counts().head(8).to_dict())

# all BRAF mutations are missense? class balance at the hotspot
hot=braf_uniq[braf_uniq.patient.isin(v600_any)]
print('\nhotspot variant classes:', hot.Variant_Classification.value_counts().to_dict())

# mutual exclusivity
nrasq61=set(maf[(maf.Hugo_Symbol=='NRAS') & maf.all_effects.str.contains('Q61',na=False)].patient)
nf1=set(maf[maf.Hugo_Symbol=='NF1'].patient); allp=set(maf.patient)
print('\nNRAS Q61: %d (%.1f%%); overlap V600E/K: %d'%(len(nrasq61),100*len(nrasq61)/n_pat,len(v600_any&nrasq61)))
print('Fisher V600-any vs NRAS-Q61 OR=%.4f p=%.2e'%st.fisher_exact(
 [[len(v600_any&nrasq61),len(v600_any-nrasq61)],[len(nrasq61-v600_any),len(allp-v600_any-nrasq61)]]))
print('Fisher V600-any vs NF1 OR=%.4f p=%.2e'%st.fisher_exact(
 [[len(v600_any&nf1),len(v600_any-nf1)],[len(nf1-v600_any),len(allp-v600_any-nf1)]]))
mapk= braf_any|nrasq61|nf1|set(maf[maf.Hugo_Symbol=='MAP2K1'].patient)|set(maf[maf.Hugo_Symbol=='MAP2K2'].patient)
print('BRAF/RAS/NF1/MAP2K-altered: %d (%.1f%%)'%(len(mapk),100*len(mapk)/n_pat))

burden=maf.groupby('patient').size()
print('mutation burden median all %.0f vs V600E %.0f vs V600K %.0f'%(
 burden.median(), burden[list(v600e)].median(), burden[list(v600k)].median()))

status=pd.DataFrame({'patient':sorted(allp)})
for nm,s in [('BRAF_V600E',v600e),('BRAF_V600K',v600k),('BRAF_V600other',v600_other),
             ('BRAF_other',braf_other),('NRAS_Q61',nrasq61),('NF1_mut',nf1)]:
    status[nm]=status.patient.isin(s)
status.to_csv('skcm_patient_driver_status.csv',index=False)
