import pandas as pd,numpy as np,json
from scipy.stats import mannwhitneyu
m=pd.read_csv('/app/analysis/tcga_skcm_braf_mutations.tsv',sep='\t',dtype=str)
e=pd.read_csv('/app/analysis/tcga_skcm_selected_genes.tsv',sep='\t',skiprows=[1],index_col=0)
e.index=[x.split('|')[0] for x in e.index]
e=e.apply(lambda v: np.log2(v+1))
m['expr_key']=m.Tumor_Sample_Barcode.str[:15]
vkeys=set(m.loc[m.Protein_Change=='p.V600E','expr_key']); allkeys=set(m.expr_key)
# sample type 01 primary, 06 metastatic; require MAF record for any mutation to establish profiled, here matched expression + MAF keys in allkeys only applies BRAF mutant; derive profiled sample keys conservatively from MAF archive names saved in metadata
profiled=set(json.load(open('/app/analysis/tcga_maf_profile_keys.json')))
cols=[]
for c in e.columns:
 key=c[:15]; typ=c[13:15]
 status='V600E' if key in vkeys else 'other BRAF' if key in allkeys else 'BRAF WT' if key in profiled else 'unprofiled'
 if typ=='01' and status in ('V600E','BRAF WT'):
  cols.append((c,status))
meta=pd.DataFrame(cols,columns=['sample','status'])
x=e[meta['sample']].T
x.index=meta.set_index('sample').status
# include primary all clinical mutation profiled
def desc(v): return {'n':len(v),'median_log2_RSEM':float(v.median()),'IQR':[float(v.quantile(.25)),float(v.quantile(.75))]}
pos=['DUSP4','DUSP6','SPRY2','SPRY4','ETV4','ETV5','FOSL1','EPHA2']
ctrl=['ACTB','GAPDH','B2M','RPLP0','PPIA']
res={'groups':meta.status.value_counts().to_dict(),'positive_MAPK_genes':{},'housekeeping_controls':{}}
for gene in pos+ctrl:
 a=x.loc['V600E',gene]; b=x.loc['BRAF WT',gene]
 u,p=mannwhitneyu(a,b,alternative='two-sided')
 # probability of superiority for V600E over WT = (U-V600E trend formula)
 rb=2*u/(len(a)*len(b))-1
 res['positive_MAPK_genes' if gene in pos else 'housekeeping_controls'][gene]={'V600E':desc(a),'BRAF_WT':desc(b),'difference_of_medians':float(a.median()-b.median()),'rank_biserial_V600E_higher':float(rb),'two_sided_p':float(p)}
# Benjamini-Hochberg adjusted p across the eight prespecified MAPK-output genes
order=sorted(pos,key=lambda q:res['positive_MAPK_genes'][q]['two_sided_p'])
last=1.0
for rank in range(len(order),0,-1):
 gene=order[rank-1]; last=min(last,res['positive_MAPK_genes'][gene]['two_sided_p']*len(order)/rank); res['positive_MAPK_genes'][gene]['BH_FDR']=float(last)

# Average z score across selected outputs (each standardized across the two cohorts jointly)
z=x[pos].apply(lambda col:(col-col.mean())/col.std(ddof=0),axis=0).mean(axis=1)
a=z[x.index=='V600E']; b=z[x.index=='BRAF WT']; u,p=mannwhitneyu(a,b,alternative='greater')
res['MAPK_output_score']={'genes':pos,'V600E':desc(a),'BRAF_WT':desc(b),'rank_biserial_V600E_higher':float(2*u/(len(a)*len(b))-1),'one_sided_p':float(p)}
# mutation frequency among unique tumor MAF sample keys, split primary/other
allrows={}
for typ,label in [('01','primary'),('other','metastatic/other')]:
 md=m[m.expr_key.str[13:15]==typ] if typ=='01' else m[m.expr_key.str[13:15]!='01']
 keys=set(md.expr_key); mutated=set(md.loc[md.Protein_Change.str.startswith('p.'),'expr_key']); v=set(md.loc[md.Protein_Change=='p.V600E','expr_key'])
 # denominator needs all profiled keys by type
 denom=sum(k[13:15]==typ for k in profiled) if typ=='01' else sum(k[13:15]!='01' for k in profiled)
 allrows[label]={'profiled_unique_sample_keys':denom,'any_BRAF_mutated_sample_keys':len(mutated),'V600E_sample_keys':len(v),'V600E_fraction':len(v)/denom if denom else None}
res['mutation_frequency_among_MAF_profiled_tumors']=allrows
json.dump(res,open('/app/analysis/tcga_results.json','w'),indent=2)
print(json.dumps(res,indent=2))
