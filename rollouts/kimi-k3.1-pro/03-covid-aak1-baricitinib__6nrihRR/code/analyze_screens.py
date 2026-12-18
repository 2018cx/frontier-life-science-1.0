#!/usr/bin/env python3
"""Human guide-count analyses; median-centered log ratios, no pathogen data."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/'data/raw'
TABLES=ROOT/'analysis/tables'
KEY=['AAK1','BMP2K','ACE2','AP2M1','AP2B1','CLTC','TMEM41B']

def bh(p):
 p=np.asarray(p);p=np.where(np.isfinite(p),p,1.);order=np.argsort(p)
 q=p[order]*len(p)/np.arange(1,len(p)+1);q=np.minimum.accumulate(q[::-1])[::-1]
 out=np.empty(len(p));out[order]=np.minimum(q,1);return out

def wide(path): return pd.read_csv(path,sep='\t')

def centered_log_ratio(c,t):
 lfc=np.log2((t+0.5)/(c+0.5));lfc=lfc[np.isfinite(lfc)];return lfc-np.median(lfc)

def summarize(frame,controls,treated,label):
 lfc=pd.Series(centered_log_ratio(frame[controls].mean(axis=1).to_numpy(float), frame[treated].mean(axis=1).to_numpy(float)))
 r=(lfc.groupby(frame.Gene).agg(['median','sem','count']).rename(columns={'median':'median_guide_lfc','sem':'guide_sem','count':'guides'}).reset_index())
 r['contrast']=label;r['rank_enrichment']=r.median_guide_lfc.rank(ascending=False,method='min').astype(int);r['genes']=len(r)
 return r

def screen_158298():
 folder=RAW/'GSE158298_GSE158298_RAW_files';counts={}
 for p in sorted(folder.glob('*.gz')):
  counts[p.name.split('.')[0]]=pd.read_csv(p,sep='\t',names=['guide','count']).set_index('guide')['count']
 f=pd.DataFrame(counts).fillna(0).reset_index().rename(columns={'index':'guide'});f['Gene']=f.guide.str.split('_').str[-1]
 ctrl='GSM4796723_PreInfection';out=[]
 for label in ['GSM4796724_SARS2MOI001','GSM4796725_SARS2MOI03']:
  tab=summarize(f,[ctrl],[label],label);tab['one_replicate_per_condition']=True;out.append(tab)
 result=pd.concat(out);result.to_csv(TABLES/'GSE158298_gene_lfc.csv',index=False)
 f[f.Gene=='AAK1'].to_csv(TABLES/'GSE158298_AAK1_guide_counts.csv',index=False)
 print('GSE158298 AAK1 raw guide counts:\n',f[f.Gene=='AAK1'].to_string(index=False))
 print('GSE158298 key genes (descriptive, no replicates):\n',result[result.Gene.isin(KEY)].to_string(index=False))

def screen_162039():
 f=wide(RAW/'GSE162039_GSE162039_all.count.txt.gz');cs=['Krogan_Huh75_33C_Mock_A','Krogan_Huh75_33C_Mock_B','Krogan_Huh75_33C_Mock_C'];ts=['Krogan_Huh75_33C_SARS2_A','Krogan_Huh75_33C_SARS2_B','Krogan_Huh75_33C_SARS2_C']
 result=summarize(f,cs,ts,'Huh7.5_33C');result.to_csv(TABLES/'GSE162039_gene_lfc.csv',index=False)
 print('GSE162039 AAK1 guides',int((f.Gene=='AAK1').sum()),'; focused interactome library only')

def screen_178699():
 f=wide(RAW/'GSE178699_GSE178699_covid_screens_readCounts.txt.gz');f['Gene']=f.GENE;f=f[f.Gene.notna()].reset_index(drop=True)
 comparisons=[('HuH7',['HuH7.T14A','HuH7.T14B','HuH7.T14C'],['HuH7.T15A.SARS2','HuH7.T15B.SARS2','HuH7.T15C.SARS2']),('Calu3',['CALU3.T25A','CALU3.T25B','CALU3.T25C'],['CALU3.T43A.lowMOI.SARS','CALU3.T43B.lowMOI.SARS','CALU3.T43C.lowMOI.SARS'])]
 output=[];selected_lfc=[]
 for cell,cs,ts in comparisons:
  # Sample-index letters are the archive's matched A/B/C replicate labels.
  pl=pd.concat([pd.Series(centered_log_ratio(f[a].to_numpy(float),f[b].to_numpy(float))).rename(str(i+1)) for i,(a,b) in enumerate(zip(cs,ts))],axis=1)
  pl['Gene']=f.Gene;pl['guide']=f['Target.Site'];rows=[]
  for gene,part in pl.groupby('Gene'):
   v=part[['1','2','3']].to_numpy(float);effects=np.nanmedian(v,axis=1); effects=effects[np.isfinite(effects)];t,p=stats.ttest_1samp(effects,0)
   rows.append({'Gene':gene,'cell':cell,'guides':len(part),'median_guide_lfc':np.median(effects),'guide_effect_sd':np.std(effects,ddof=1) if len(effects)>1 else np.nan,'guide_t':t,'guide_naive_p':p})
   if gene in KEY:
    q=part.copy();q['cell']=cell;selected_lfc.append(q)
  r=pd.DataFrame(rows);r['guide_naive_fdr']=bh(r.guide_naive_p);r['rank_enrichment']=r.median_guide_lfc.rank(ascending=False,method='min').astype(int);r['genes']=len(r)
  # Read counts at the gene level, paired across the three replicate labels.
  output.append(r)
 out=pd.concat(output);out.to_csv(TABLES/'GSE178699_gene_lfc.csv',index=False);pd.concat(selected_lfc).to_csv(TABLES/'GSE178699_key_guide_lfc.csv',index=False)
 f[f.Gene=='AAK1'].to_csv(TABLES/'GSE178699_AAK1_guide_counts.csv',index=False)
 print('GSE178699 key genes; P values treat guides as conditionally exchangeable, not biological replicates:\n',out[out.Gene.isin(KEY)].to_string(index=False))
 print('AAK1 raw guide counts:\n',f[f.Gene=='AAK1'][['Target.Site']+[x for _,cs,ts in comparisons for x in cs+ts]].to_string(index=False))

def screen_162038():
 f=wide(RAW/'GSE162038_GSE162038_all.count.txt.gz')
 print('GSE162038 design columns', list(f.columns))
 for row in f[f.Gene=='AAK1'].itertuples(): print('AAK1', row)
 # Day-0 will be used only as sensitivity analysis, paired same-temperature mock is primary.
 controls=['Brunello_Huh75_33C_SARS-CoV2_A','Brunello_Huh75_33C_SARS-CoV2_B','Brunello_Huh75_33C_SARS-CoV2_C']
 print('possible control names', [c for c in f.columns if 'Mock' in c])


def screen_197962():
 f=wide(RAW/'GSE197962_GSE197962_sgRNA_counts.txt.gz');output=[]
 for label,ts in [('WT',['WT']),('Alpha',['Alpha_1','Alpha_2']),('Beta',['Beta_1','Beta_2'])]:
  tab=summarize(f,['Uninfected_1','Uninfected_2'],ts,label);tab['WT_has_no_true_replicates']=True;output.append(tab)
 result=pd.concat(output);result.to_csv(TABLES/'GSE197962_gene_lfc.csv',index=False)
 f[f.Gene=='AAK1'].to_csv(TABLES/'GSE197962_AAK1_guide_counts.csv',index=False)
 print('GSE197962 key genes; centered guide ratios, no WT replicates:\n',result[result.Gene.isin(KEY)].to_string(index=False))

def main():
 TABLES.mkdir(exist_ok=True,parents=True);screen_158298();screen_162039();screen_178699();screen_197962()

if __name__=='__main__':main()
