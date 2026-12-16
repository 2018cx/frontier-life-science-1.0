from pathlib import Path
from openpyxl import load_workbook
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
p=Path(__file__).parent; raw=p/'raw'; tables=p/'tables'

def sheet(s):
    it=s.values
    return pd.DataFrame(it,columns=next(it))

def book(key):
    f=next(raw.glob('*'+key+'*.xlsx')); b=load_workbook(f,read_only=True,data_only=True)
    print(f.name,'using read sheet',b.sheetnames[1],flush=True)
    return b,sheet(b.worksheets[1])

cal,cl=book('3_Calu'); cc,ca=book('5_Caco'); mapping=sheet(cc.worksheets[2]); print('mapping duplicates',mapping['sgRNA Sequence'].duplicated().sum());
mapping=mapping.drop_duplicates().drop_duplicates('sgRNA Sequence',keep=False); print('after excluding ambiguous sequences',mapping['sgRNA Sequence'].duplicated().sum()); assert mapping['sgRNA Sequence'].is_unique
ca=ca.merge(mapping,left_on='Construct Barcode',right_on='sgRNA Sequence',validate='one_to_one',how='left')
print('Caco unmapped or ambiguous',ca['Gene Symbol'].isna().sum())
ambig=cl['Guide'].duplicated(keep=False); counts=cl.columns[2:]; print('Calu duplicated guides with differing count profiles',len(cl.loc[ambig].groupby('Guide')[list(counts)].nunique().loc[lambda u:(u>1).any(axis=1)])); print('Calu target rows before filtering',cl.loc[cl['Gene Symbol'].eq('AAK1'),['Guide','Gene Symbol']].to_dict('records')); cal_label=cl[['Guide','Gene Symbol']].drop_duplicates(); bad=cal_label['Guide'].duplicated(keep=False); cl=cl.drop_duplicates('Guide').copy(); cl.loc[cl['Guide'].isin(cal_label.loc[bad,'Guide']),'Gene Symbol']=None
ig=pd.read_csv(next(raw.glob('GSE237122_IGROV*.gz')),sep='\t').rename(columns={'Gene':'Gene Symbol'})

variants=pd.read_csv(raw/'GSE197962_sgRNA_counts.txt.gz',sep='\t').rename(columns={'Gene':'Gene Symbol'}); variants['mock_sum']=variants.Uninfected_1+variants.Uninfected_2

panels=[('Calu-3 independent GSE197962',variants,'sgRNA',[(11,2),(7,3),(8,4),(7,5),(8,6)],None),('Calu-3',cl,'Guide',[(3,4),(3,5),(6,7),(8,9),(8,10)],'pDNA'),('Caco-2-ACE2',ca,'Construct Barcode',[(2,3),(4,5)],'pDNA'),('IGROV-1 SARS-CoV-2',ig,'sgRNA',[(2,4)],None),('IGROV-1 OC43 comparator',ig,'sgRNA',[(2,3)],None)]
controls={'AAK1','ACE2','TMPRSS2','CTSL','GAK','BMP2K','STK16','ACTB','RPL4','AAVS1'}
results=[]; summary=[]
for label,d,guide,pairs,plasmid in panels:
    cols=list(d.columns); print(f'\n{label}: {len(d)} rows, {d["Gene Symbol"].nunique()} labels, {d[guide].nunique()} guide ids'); print(d['Gene Symbol'].value_counts().head(8).to_dict()); assert d[guide].is_unique
    scores=[]
    for j,(a,b) in enumerate(pairs,1):
        inp=pd.to_numeric(d.iloc[:,a]); out=pd.to_numeric(d.iloc[:,b]); assert min(inp.min(),out.min())>=0
        ic=inp/inp.sum()*1e6; oc=out/out.sum()*1e6
        s=np.log2((oc+.5)/(ic+.5)).where(inp>=10); scores.append(s)
        print(j,cols[a],'=>',cols[b], 'depths',inp.sum(),out.sum(),'qualified guides',s.count(),'output zeros',sum(out==0));
        for gidx in d.index[d['Gene Symbol'].isin(controls)]:
            results.append([label,j,d.at[gidx,'Gene Symbol'],d.at[gidx,guide],inp[gidx],out[gidx],s[gidx]])
    eff=pd.concat(scores,axis=1)
    if len(pairs)>1:
        print('pairwise Spearman (shared baseline in some arms):',eff.corr(method='spearman').round(3).to_numpy())
    gscore=pd.concat([d['Gene Symbol'],eff],axis=1).groupby('Gene Symbol').median()
    median_guide=eff.median(axis=1); med=pd.DataFrame({'gene':d['Gene Symbol'],'guide_score':median_guide}).groupby('gene').agg(n=('guide_score','count'),score=('guide_score','median'))
    eligible=med[med.n>=2]; rank=eligible.score.rank(ascending=False,method='min'); print('eligible genes',len(eligible));
    for g in sorted(controls&set(med.index)):
        print(g, 'qualified guides',int(med.at[g,'n']),'median guide',round(med.at[g,'score'],3),'rank',rank.get(g),'arm medians',gscore.loc[g].round(3).tolist());
        summary.append([label,g,med.at[g,'n'],med.at[g,'score'],rank.get(g),len(eligible),','.join(map(str,gscore.loc[g].round(6)))])
    is_nt=d['Gene Symbol'].astype(str).str.lower().str.contains('non.target|neg.control|^ntc|^control|^no_site|^one_intergenic|^nontargetcontrol',regex=True)
    if is_nt.any(): print('nontargeting-like labels',d.loc[is_nt,'Gene Symbol'].value_counts().head(8).to_dict(),'median score',median_guide[is_nt].median())
    for min_in,pc in [(5,.5),(25,.5),(10,1.)]:
        v=[]
        for a,b in pairs:
            z=d.iloc[:,a]; w=d.iloc[:,b]; v.append(np.log2((w/w.sum()*1e6+pc)/(z/z.sum()*1e6+pc)).where(z>=min_in))
        sv=pd.concat(v,axis=1).median(axis=1).groupby(d['Gene Symbol']).median(); print('sensitivity',min_in,pc,sv.reindex(['AAK1','ACE2','TMPRSS2']).round(3).to_dict())
pd.DataFrame(results,columns=['screen','arm','gene','guide','input','selected','log2_cpm_ratio']).to_csv(tables/'screen_guide_controls.tsv',sep='\t',index=False)
pd.DataFrame(summary,columns=['screen','gene','qualified_guides','median_guide_score','enrichment_rank','eligible_genes','arm_medians']).to_csv(tables/'screen_summary.tsv',sep='\t',index=False)
