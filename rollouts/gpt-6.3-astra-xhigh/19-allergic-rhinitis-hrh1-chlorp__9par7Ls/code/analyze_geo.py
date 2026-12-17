#!/usr/bin/env python3
"""Targeted raw-count reanalysis of GEO GSE261239 nasal provocation RNA-seq."""
import gzip, csv, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, mannwhitneyu
from datetime import datetime

ROOT=Path('/app/analysis')

def bh_adjust(values):
    p=np.asarray(values,float)
    safe=np.where(np.isfinite(p),p,1.0)
    order=np.argsort(safe); ranked=safe[order]
    adj=np.minimum.accumulate((ranked*len(ranked)/np.arange(1,len(ranked)+1))[::-1])[::-1]
    out=np.empty_like(adj); out[order]=np.minimum(adj,1.0)
    return out
meta={}
text=gzip.open(ROOT/'GSE261239_family.soft.gz','rt').read()
for block in text.split('^SAMPLE = ')[1:]:
    lines=block.splitlines(); gsm=lines[0]; d={}
    for line in lines:
        if line.startswith('!Sample_') and ' = ' in line:
            k,v=line.split(' = ',1); d.setdefault(k,[]).append(v)
    chars=d.get('!Sample_characteristics_ch1',[])
    def val(key):
        return next((v.split(': ',1)[1] for v in chars if v.lower().startswith(key.lower()+': ')), '')
    title=d.get('!Sample_title',[''])[0]
    description=d.get('!Sample_description',[''])[0]
    if description.startswith('SS'):
        meta[description]={'gsm':gsm,'subject':title.split(';')[0], 'group':val('disease state'), 'treatment':val('treatment'), 'time':val('time point'), 'date':val('date of_sample_acquisition')}

files={'Allergic':'GSE261239_Allergic_raw_gene_counts_GeneSymbols_GeneTypes.tsv.gz',
       'Non-allergic':'GSE261239_Nonallergic_raw_gene_counts_GeneSymbols_GeneTypes.tsv.gz'}
# Save visit timing from the original sample characteristics, which are important to interpreting the matched analysis.
visits=[]
for sample, m in meta.items():
    if m['date']:
        visits.append({'sample':sample,'subject':m['subject'],'group':m['group'],'treatment':m['treatment'],
                       'allergen_timepoint':m['time'],'date':m['date']})
visit_df=pd.DataFrame(visits)
visit_df['date']=pd.to_datetime(visit_df.date,format='%d.%m.%Y')
visit_df.to_csv(ROOT/'GSE261239_visit_metadata.tsv',sep='\t',index=False)
wide=visit_df.pivot(index=['group','subject'],columns='treatment',values='date')
wide['N1_to_N2_days']=(wide['Birch pollen extract']-wide['Saline nasal spray']).dt.days
wide.reset_index().to_csv(ROOT/'GSE261239_visit_intervals.tsv',sep='\t',index=False)
print('N1 saline to N2 allergen visit interval days, n/min/median/max:',len(wide),int(wide.N1_to_N2_days.min()),float(wide.N1_to_N2_days.median()),int(wide.N1_to_N2_days.max()))
rows=[]
for group,file in files.items():
    df=pd.read_csv(ROOT/file,sep='\t')
    smp=[c for c in df.columns if c.startswith('SS')]
    # Gene symbols are duplicated in the source; retain symbol rows, summed by symbol.
    counts=df.groupby('GeneSymbol',dropna=True)[smp].sum()
    lib=counts.sum(axis=0)
    selected=['HRH1','HRH2','HRH3','HRH4','HDC','HNMT','PECAM1','VWF','TRPV1','SCN10A','TAC1']
    for gene in selected:
        if gene not in counts.index: continue
        for sample in smp:
            m=meta[sample]
            rows.append({'group':group,'gene':gene,'sample':sample,**m,'raw_count':int(counts.loc[gene,sample]),'library_size':int(lib[sample]),'CPM':counts.loc[gene,sample]/lib[sample]*1e6})
    # Keep full HRH family genes for count context.
    for gene in ['HRH1','HRH2','HRH3','HRH4']:
        if gene in counts.index:
            for sample in smp:
                m=meta[sample]
                rows.append({'group':group,'gene':gene,'sample':sample,**m,'raw_count':int(counts.loc[gene,sample]),'library_size':int(lib[sample]),'CPM':counts.loc[gene,sample]/lib[sample]*1e6})
expr=pd.DataFrame(rows).drop_duplicates(['group','gene','sample'])
expr.to_csv(ROOT/'GSE261239_targeted_expression.tsv',sep='\t',index=False)

# Paired challenge effects: saline at day N1 versus allergen at recorded T in N2 for same subject.
results=[]
for group in files:
    for gene in ['HRH1','HRH2','HRH3','HRH4','HDC','HNMT','PECAM1','VWF','TRPV1','SCN10A','TAC1']:
        z=expr[(expr.group==group)&(expr.gene==gene)]
        if z.empty: continue
        p=[]
        for subject,sub in z.groupby('subject'):
            s=sub[sub.treatment.str.startswith('Saline')]
            a=sub[sub.treatment.str.startswith('Birch')]
            if len(s)==1 and len(a)==1:
                p.append((subject,s.iloc[0],a.iloc[0]))
        diffs=np.array([np.log2((a.CPM+0.1)/(s.CPM+0.1)) for _,s,a in p],float)
        if len(diffs):
            try: stat,pv=wilcoxon(diffs,alternative='two-sided',zero_method='wilcox',method='auto')
            except ValueError: stat,pv=np.nan,np.nan
            results.append({'group':group,'gene':gene,'n_pairs':len(diffs),'n_allergen_zero_raw':sum(a.raw_count==0 for _,s,a in p),'n_saline_zero_raw':sum(s.raw_count==0 for _,s,a in p),
                'median_allergen_CPM':float(np.median([a.CPM for _,s,a in p])),'median_saline_CPM':float(np.median([s.CPM for _,s,a in p])),
                'median_log2FC_pseudocpm':float(np.median(diffs)),'mean_log2FC_pseudocpm':float(np.mean(diffs)),'wilcoxon_stat':float(stat),'wilcoxon_p_unadjusted':float(pv),
                'paired_visit_intervals_days':';'.join(str((datetime.strptime(a.date,'%d.%m.%Y')-datetime.strptime(s.date,'%d.%m.%Y')).days) for _,s,a in p),
                'pairs':' ; '.join(f'{sub}:{s.sample}->{a.sample}({a.time})' for sub,s,a in p)})
res=pd.DataFrame(results)
res['BH_q_within_group_targeted_genes']=res.groupby('group').wilcoxon_p_unadjusted.transform(bh_adjust)
res.to_csv(ROOT/'GSE261239_paired_targeted_stats.tsv',sep='\t',index=False)
baseline=[]
for gene in ['HRH1','HRH2','HRH3','HRH4','HDC','HNMT','PECAM1','VWF','TRPV1','SCN10A','TAC1']:
    z=expr[(expr.gene==gene)&expr.treatment.str.startswith('Saline')]
    aa=z[z.group=='Allergic'].CPM.to_numpy(); nn=z[z.group=='Non-allergic'].CPM.to_numpy()
    if len(aa) and len(nn):
        test=mannwhitneyu(aa,nn,alternative='two-sided')
        baseline.append({'gene':gene,'n_allergic_salinetreated':len(aa),'n_nonalergic_salinetreated':len(nn),
          'median_CPM_allergic':float(np.median(aa)),'median_CPM_nonallergic':float(np.median(nn)),
          'detected_allergic':int(sum(z[z.group=='Allergic'].raw_count>0)),
          'detected_nonallergic':int(sum(z[z.group=='Non-allergic'].raw_count>0)),
          'mannwhitney_U':float(test.statistic),'mannwhitney_p_unadjusted':float(test.pvalue)})
pd.DataFrame(baseline).to_csv(ROOT/'GSE261239_baseline_group_stats.tsv',sep='\t',index=False)
change=[]
for gene in ['HRH1','HRH2','HRH3','HRH4','HDC','HNMT','PECAM1','VWF','TRPV1','SCN10A','TAC1']:
    z=expr[expr.gene==gene]
    vals=[]
    for (group,subject),sub in z.groupby(['group','subject']):
        saline=sub[sub.treatment.str.startswith('Saline')]
        allergen=sub[sub.treatment.str.startswith('Birch')]
        if len(saline)==1 and len(allergen)==1:
            delta=float(np.log2((allergen.iloc[0].CPM+0.1)/(saline.iloc[0].CPM+0.1)))
            vals.append((group,subject,delta))
    a=np.array([v[2] for v in vals if v[0]=='Allergic']); n=np.array([v[2] for v in vals if v[0]=='Non-allergic'])
    if len(a) and len(n):
        test=mannwhitneyu(a,n,alternative='two-sided')
        change.append({'gene':gene,'n_allergic_pairs':len(a),'n_nonallergic_pairs':len(n),'median_log2_delta_allergic':float(np.median(a)),
          'median_log2_delta_nonallergic':float(np.median(n)),'mannwhitney_p_delta':float(test.pvalue)})
change=pd.DataFrame(change)
change['BH_q_within_targeted_genes']=bh_adjust(change.mannwhitney_p_delta)
change.to_csv(ROOT/'GSE261239_group_interaction_stats.tsv',sep='\t',index=False)
print('Samples parsed:',len(meta),'| count features:',len(pd.read_csv(ROOT/files['Allergic'],sep='\t',usecols=[1])),'| paired summaries:',len(res))
print('\nHRH expression by group:')
print(expr[expr.gene.isin(['HRH1','HRH2','HRH3','HRH4'])].groupby(['group','gene']).agg(n=('sample','nunique'),median_count=('raw_count','median'),detected=('raw_count',lambda x:int((x>0).sum())),median_CPM=('CPM','median')).to_string())
print('\nPaired challenge:')
print(res[res.gene.isin(['HRH1','HRH2','HRH3','HRH4','PECAM1','VWF','TRPV1','SCN10A'])][['group','gene','n_pairs','median_saline_CPM','median_allergen_CPM','median_log2FC_pseudocpm','wilcoxon_p_unadjusted']].to_string(index=False))
print('\nBaseline saline group comparison:')
print(pd.DataFrame(baseline).query("gene in ['HRH1','HRH2','HRH3','HRH4']").to_string(index=False))
print('\nAllergen-minus-saline change compared between groups (exploratory):')
print(change.query("gene in ['HRH1','HRH2','HRH3','HRH4','TRPV1']").to_string(index=False))
