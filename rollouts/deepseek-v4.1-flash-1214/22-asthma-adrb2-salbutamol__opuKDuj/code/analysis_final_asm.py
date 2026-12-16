import gzip,json,math
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

def meta_from_series(path):
    chars=[]; titles=[]
    with gzip.open(path,'rt',errors='replace') as f:
        for line in f:
            if line.startswith('!Sample_characteristics_ch1'):
                chars.append([x.strip('"') for x in line.rstrip().split('\t')[1:]])
            elif line.startswith('!Sample_title'):
                titles=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
    rows=[]
    for i,t in enumerate(titles):
        d={'title':t}
        for c in chars:
            k,v=c[i].split(':',1);d[k.strip()]=v.strip()
        rows.append(d)
    return pd.DataFrame(rows)

# GSE58434
meta=meta_from_series('/app/data/geo/GSE58434_series_matrix.txt.gz')
fp=pd.read_csv('/app/data/geo/GSE58434_All_Sample_FPKM_Matrix.txt.gz',sep='\t',low_memory=False)
cols=[c for c in fp if c.startswith('S-')]
m=meta.set_index('title').loc[cols].reset_index()
counts={f'{d}/{t}':int(((m.disease==d)&(m.treatment==t)).sum()) for d in ['Asthma','Control'] for t in ['Baseline','Albuterol','Vitamin-D']}
x=fp[['gene_short_name']+cols].groupby('gene_short_name')[cols].sum(); log=np.log2(x+1)
base=m[m.treatment=='Baseline'][['title','donor','disease']];alb=m[m.treatment=='Albuterol'][['title','donor','disease']]
pairs=base.merge(alb,on=['donor','disease'],suffixes=('_base','_alb'))
B=log[pairs.title_base].to_numpy();A=log[pairs.title_alb].to_numpy();delta=A-B
t,p=stats.ttest_rel(A,B,axis=1);q=multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]
diff=pd.DataFrame({'gene':log.index,'delta':delta.mean(1),'ci_lo':[stats.t.interval(.95,len(v)-1,loc=np.mean(v),scale=stats.sem(v))[0] for v in delta],'ci_hi':[stats.t.interval(.95,len(v)-1,loc=np.mean(v),scale=stats.sem(v))[1] for v in delta],'p':p,'q':q,'up':(delta>0).sum(1),'down':(delta<0).sum(1)}).set_index('gene')
# baseline disease contrast
ba=m[(m.disease=='Asthma')&(m.treatment=='Baseline')].title;bc=m[(m.disease=='Control')&(m.treatment=='Baseline')].title
asth=log[ba].to_numpy();ctrl=log[bc].to_numpy();bt,bp=stats.ttest_ind(asth,ctrl,axis=1,equal_var=False)
# group-specific deltas and interaction
pa=pairs[pairs.disease=='Asthma'];pc=pairs[pairs.disease=='Control']
da=log[pa.title_alb].to_numpy()-log[pa.title_base].to_numpy();dc=log[pc.title_alb].to_numpy()-log[pc.title_base].to_numpy()
selected=['ADRB2','ADRB1','ADRB3','TAGLN','CNN1','ACTA2','PDE4D','ADRBK1','ARRB2','CREB1','ADCY5','ADCY6','PTGIR','ADORA2B','ADORA2A','VIPR1','VIPR2','DUSP1','NR4A1']
expr={}
med=x.median(axis=1);rank=med.rank(method='min',ascending=False);n_rank=int((x.max(axis=1)>0).sum())
for g in selected:
 if g not in x.index:continue
 i=log.index.get_loc(g); row=diff.loc[g]
 expr[g]={'median_FPKM':float(x.loc[g].median()),'min_FPKM':float(x.loc[g].min()),'max_FPKM':float(x.loc[g].max()),'detected_samples':int((x.loc[g]>0).sum()),'n_samples':len(cols),'median_rank':int(rank[g]),'rank_n':n_rank,'albuterol_delta_log2_mean':float(row['delta']),'delta_ci95':[float(row.ci_lo),float(row.ci_hi)],'paired_p':float(row.p),'BH_q':float(row.q),'n_up':int(row.up),'n_down':int(row.down),'baseline_asthma_minus_control_log2':float(asth[i].mean()-ctrl[i].mean()),'baseline_disease_p_welch':float(bp[i]),'asthma_delta':float(da[i].mean()),'control_delta':float(dc[i].mean())}
# interaction ADRB2
i=log.index.get_loc('ADRB2');inter=stats.ttest_ind(da[i],dc[i],equal_var=False)
summary={'sample_counts':counts,'matrix_samples':len(cols),'paired_donors':len(pairs),'pairs_by_disease':pairs.disease.value_counts().to_dict(),'selected_gene_statistics':expr,'ADRB2_group_interaction':{'asthma_minus_control_delta_log2':float(da[i].mean()-dc[i].mean()),'Welch_p':float(inter.pvalue)}}

# GSE52778 independent 4 replicate lines per treatment
fp2=pd.read_csv('/app/data/geo/GSE52778_All_Sample_FPKM_Matrix.txt.gz',sep=r'\s+',low_memory=False)
groups={g:[c for c in fp2.columns if c.startswith(g+'_LL')] for g in ['Untreated','Alb','Dex','Alb_Dex']}
x2=fp2[['gene_short_name']+sum(groups.values(),[])].groupby('gene_short_name')[sum(groups.values(),[])].sum();l2=np.log2(x2+1)
sel2=['ADRB2','ADRB1','ADRB3','TAGLN','CNN1','ACTA2','DUSP1','NR4A1']
expr2={}
for g in sel2:
 if g not in x2.index:continue
 a=l2[groups['Alb']].to_numpy()[l2.index.get_loc(g)];u=l2[groups['Untreated']].to_numpy()[l2.index.get_loc(g)]
 expr2[g]={'median_FPKM':float(x2.loc[g].median()),'min_FPKM':float(x2.loc[g].min()),'max_FPKM':float(x2.loc[g].max()),'detected_samples':int((x2.loc[g]>0).sum()),'n_samples':sum(len(v) for v in groups.values()),'albuterol_minus_untreated_log2':float(a.mean()-u.mean()),'Welch_p_n4_each':float(stats.ttest_ind(a,u,equal_var=False).pvalue)}
summary['GSE52778']={'samples_per_group':{k:len(v) for k,v in groups.items()},'gene_statistics':expr2}
print(json.dumps(summary,indent=2))
open('/app/data/asm_final.json','w').write(json.dumps(summary,indent=2))
