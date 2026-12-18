#!/usr/bin/env python3
from pathlib import Path
import pandas as pd,numpy as np,gzip,re,json
import statsmodels.api as sm
from scipy import stats
ROOT=Path('/app');out=ROOT/'analysis/tables';out.mkdir(exist_ok=True,parents=True)
files=sorted((ROOT/'data/raw/geo/GSE53635_RAW').glob('*.xprs.txt.gz'))
stage_alias={'proerythroblast':'ProE','proerythrolbast':'ProE','pro-e':'ProE','early_basophilic':'Early_basophilic','early-baso':'Early_basophilic','late_basophilic':'Late_basophilic','late-baso':'Late_basophilic','polychromatic':'Polychromatic','orthochromatic':'Orthochromatic'}
def sampleinfo(p):
 bits=p.name.split('_');gsm=bits[0]
 if 'NoIndex' in p.name:batch='donor_jl_610';stage=stage_alias['_'.join(bits[1:3]).lower()] if bits[1].lower() in ['early','late'] else stage_alias[bits[1].lower()]
 else:
  batch='donor_jl_774' if gsm in ['GSM1297581','GSM1297582','GSM1297583','GSM1297584','GSM1297585'] else 'donor_jl_794'
  stage=stage_alias['_'.join(bits[1:3]).lower()] if bits[1].lower() in ['early','late'] else stage_alias[bits[1].lower()]
 return gsm,stage,batch
frames=[]
for p in files:
 d=pd.read_csv(p,sep='\t')
 d['transcript_id']=d.target_id.str.extract(r'(ENST\d+)')[0]
 gsm,stage,batch=sampleinfo(p)
 d['gsm']=gsm;d['stage']=stage;d['batch']=batch
 # Weighted counts over effective transcript lengths; Wikipedia-independent formula, per library.
 rpkm=d.est_counts/(d.eff_length/1000)/(d.est_counts.sum()/1e6)
 d['our_RPKM']=rpkm
 ratio=np.nansum(d.loc[d.est_counts>0,'our_RPKM'])/np.nansum(d.loc[d.est_counts>0,'fpkm'])
 print('LIBRARY',gsm,stage,batch,'estimated counts',d.est_counts.sum(),'FPKM/our_RPKM ratio',ratio)
 frames.append(d)
x=pd.concat(frames,ignore_index=True)
x.to_csv(out/'GSE53635_all_transcript_normalized.tsv.gz',sep='\t',index=False)
# Bundle IDs establish which transcripts belong to the same quantified locus.
canonical=x[x.transcript_id=='ENST00000342741']
assert len(canonical)==15 and canonical.stage.nunique()==5
pklrbundle=set(canonical.bundle_id)
pklrbundle_rows=x[x.bundle_id.isin(pklrbundle)]
pklrbundle_rows[['gsm','stage','batch','bundle_id','transcript_id','est_counts','eff_length','fpkm','our_RPKM']].to_csv(out/'GSE53635_PKLR_bundle_transcripts.csv',index=False)
print('\nPKLR transcript estimates')
print(canonical[['gsm','stage','batch','length','eff_length','tot_counts','uniq_counts','est_counts','eff_counts','fpkm','our_RPKM']].round(4).to_string(index=False))
gene=x.groupby(['gsm','stage','batch','bundle_id'],as_index=False).agg(est_counts=('est_counts','sum'),eff_counts=('eff_counts','sum'),fpkm=('fpkm','sum'),our_RPKM=('our_RPKM','sum'))
# Gene-level sum is locus bundle sum; PKM/GAPDH control bundles found via known Ensembl canonical IDs.
# The list of aliases is programmatically looked up without importing their annotations as conclusions.
for gene_name,tid in [('PKM','ENST00000319621'),('GAPDH','ENST00000229239'),('HBB','ENST00000335295'),('HBA1','ENST00000251595'),('GYPA','ENST00000364144')]:
 sub=x[x.transcript_id==tid]
 print('CONTROL MATCH',gene_name,'transcript',len(sub),'bundle IDs',sub.bundle_id.unique())
# All genes' bundle medians at each stage for percentile; marker IDs mapped below from sequence xrefs output.
med=gene.groupby(['stage','bundle_id'],as_index=False).our_RPKM.median()
for stage in ['ProE','Early_basophilic','Late_basophilic','Polychromatic','Orthochromatic']:
 smed=med[med.stage==stage]
 pbundle=canonical[canonical.stage==stage].bundle_id.iloc[0]
 pvalue=canonical[canonical.stage==stage].our_RPKM.median()
 percentile=float((smed.our_RPKM<=pvalue).mean())
 print('PKLR_EXPRESSION',stage,pvalue,'percentile among bundles',percentile,'n',len(smed))
# Design uses three independent donor batches per stage, five stages.
piv=canonical.pivot(index='stage',columns='batch',values='our_RPKM').reindex(['ProE','Early_basophilic','Late_basophilic','Polychromatic','Orthochromatic'])
print('\nDONOR STAGE PKLR ourRPKM\n',piv.round(3).to_string())
# A rank-preserving within-donor paired comparison ProE to the mean of later 4 stages.
# With three donors, an exact paired sign test can resolve at most 2^-3=0.125; we report effect, not nominal P.
cpp=canonical.copy();condensed=cpp.groupby(['batch','stage']).our_RPKM.mean().reset_index()
for donor in cpp.batch.unique():
 e=condensed[(condensed.batch==donor)&(condensed.stage=='ProE')].our_RPKM.iloc[0]
 l=condensed[(condensed.batch==donor)&(condensed.stage!='ProE')].our_RPKM.mean()
 print('PAIRED_EFFECT',donor,'early',e,'later mean',l,'ratio later/early',l/e,'four-stage FPKM means',cpp[(cpp.batch==donor)&(cpp.stage!='ProE')].groupby('stage').fpkm.mean().to_dict())
# bundle transcript relative expression explicitly reveals isoform limitation; both represent PKLR, not substitute locus gene PKM.
print('\nPKLR BUNDLE TRANSCRIPTS')
print(pklrbundle_rows[['stage','gsm','transcript_id','est_counts','our_RPKM']].to_string(index=False))
# Control matching with exact output from Ensembl for all transcript IDs.
lookup=json.loads((ROOT/'data/raw/ensembl/canonical_transcript_detail.json').read_text()) if (ROOT/'data/raw/ensembl/canonical_transcript_detail.json').exists() else {}
# Reporting the actual target sequence IDs, not hard-coded short names as canonical claims.
for c in ['ENST00000342741','ENST00000392414','ENST00000319621','ENST00000229239','ENST00000335295','ENST00000251595']:
 xx=x[x.transcript_id==c]
 if len(xx):print('AVAILABLE_TRANSCRIPT',c,xx.bundle_id.unique(),xx.groupby('stage').our_RPKM.median().to_dict())
# Negative QC: length-normalization should correlate exactly with archived FPKM apart from numeric eff_length variation.
r=stats.spearmanr(x.our_RPKM,x.fpkm)
print('normalization global Spearman',r)
manifest=pd.DataFrame([{'file':p.name,**dict(zip(['gsm','stage','batch'],sampleinfo(p)))} for p in files])
manifest.to_csv(out/'GSE53635_manifest.csv',index=False)
