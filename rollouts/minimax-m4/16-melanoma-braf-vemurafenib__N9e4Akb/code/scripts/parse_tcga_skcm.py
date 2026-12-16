import glob,os,re,json,hashlib
import pandas as pd
files=glob.glob('/app/analysis/data/gdc_skcm_mafs/*.maf.gz')
use=['Hugo_Symbol','Chromosome','Start_Position','End_Position','Variant_Classification','Variant_Type',
     'Reference_Allele','Tumor_Seq_Allele1','Tumor_Seq_Allele2','Tumor_Sample_Barcode',
     'Matched_Norm_Sample_Barcode','Mutation_Status','HGVSc','HGVSp_Short','Transcript_ID',
     't_depth','t_ref_count','t_alt_count','n_depth','n_ref_count','n_alt_count','all_effects',
     'Protein_position','Amino_acids','Codons','gnomAD_AF','gnomAD_non_cancer_AF','case_id',
     'GDC_FILTER','hotspot','RNA_Support','RNA_depth','RNA_ref_count','RNA_alt_count','callers']
parts=[]
for i,f in enumerate(files):
    x=pd.read_csv(f,sep='\t',comment='#',usecols=lambda c:c in use,low_memory=False)
    x['source_file']=os.path.basename(f)
    parts.append(x)
    if (i+1)%100==0: print('read',i+1,flush=True)
df=pd.concat(parts,ignore_index=True)
print('rows',len(df),'files',len(files),'cases',df.case_id.nunique())
# Multiple files can represent aliquots from the same case; retain one call per genomic variant/case.
key=['case_id','Chromosome','Start_Position','End_Position','Reference_Allele','Tumor_Seq_Allele2']
df=df.sort_values(['case_id','Chromosome','Start_Position']).drop_duplicates(key)
print('dedup rows',len(df),'cases',df.case_id.nunique())
df.to_csv('/app/analysis/data/tcga_skcm_somatic_calls.tsv.gz',sep='\t',index=False,compression='gzip')
print('GDC_FILTER',df.GDC_FILTER.value_counts(dropna=False).to_dict())
# Case-level BRAF/NRAS/KRAS status based on transcript-aware all_effects.
def has_effect(row, pattern):
    return bool(re.search(pattern,str(row.get('all_effects',''))))
case=pd.DataFrame({'case_id':sorted(df.case_id.dropna().unique())})
for label,pat in [('BRAF_V600E',r'p\.V600E'),('BRAF_V600K',r'p\.V600K'),('BRAF_V600_other',r'p\.V600(?![EK])[A-Z]'),
                  ('NRAS_G12',r'p\.G12[ACDEHPSV]'),('NRAS_G13',r'p\.G13[ACDEHPSV]'),('NRAS_Q61',r'p\.Q61[ACDEHPRSTV]'),
                  ('KRAS_G12',r'p\.G12[ACDEHPSV]'),('KRAS_G13',r'p\.G13[ACDEHPSV]'),('KRAS_Q61',r'p\.Q61[ACDEHPRSTV]')]:
    hit=df.apply(lambda r: has_effect(r,pat),axis=1)
    ids=set(df.loc[hit,'case_id'])
    case[label]=case.case_id.isin(ids)
case['BRAF_V600']=case[['BRAF_V600E','BRAF_V600K','BRAF_V600_other']].any(axis=1)
case['NRAS_hotspot']=case[['NRAS_G12','NRAS_G13','NRAS_Q61']].any(axis=1)
case['KRAS_hotspot']=case[['KRAS_G12','KRAS_G13','KRAS_Q61']].any(axis=1)
case['RAS_hotspot']=case[['NRAS_hotspot','KRAS_hotspot']].any(axis=1)
case.to_csv('/app/analysis/outputs/tcga_skcm_case_driver_status.tsv',sep='\t',index=False)
print(case[['BRAF_V600E','BRAF_V600K','BRAF_V600_other','BRAF_V600','NRAS_hotspot','KRAS_hotspot','RAS_hotspot']].sum())
# BRAF V600E calls and read support
v=df[df.apply(lambda r:has_effect(r,r'p\.V600E'),axis=1)].copy()
v['t_vaf']=pd.to_numeric(v.t_alt_count,errors='coerce')/(pd.to_numeric(v.t_alt_count,errors='coerce')+pd.to_numeric(v.t_ref_count,errors='coerce'))
v.to_csv('/app/analysis/outputs/tcga_skcm_braf_v600e_calls.tsv',sep='\t',index=False)
print('V600E calls',len(v),'cases',v.case_id.nunique(),'median VAF',v.t_vaf.median(),'IQR',v.t_vaf.quantile([.25,.75]).tolist())
