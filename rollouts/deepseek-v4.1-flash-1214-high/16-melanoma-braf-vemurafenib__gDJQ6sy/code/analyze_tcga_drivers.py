import pandas as pd,json
from scipy.stats import fisher_exact
m=pd.read_csv('/app/analysis/tcga_skcm_mapk_driver_mutations.tsv',sep='\t',dtype=str)
prof=set(k[:15] for k in json.load(open('/app/analysis/tcga_maf_profile_keys.json')))
def key(x):return x[:15]
v=set(m.loc[(m.Hugo_Symbol=='BRAF')&(m.Protein_Change=='p.V600E'),'Tumor_Sample_Barcode'].map(key))
n=set(m.loc[(m.Hugo_Symbol=='NRAS')&m.Protein_Change.str.contains(r'p\.Q61',na=False),'Tumor_Sample_Barcode'].map(key))
lofclass={'Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins','Splice_Site','Translation_Start_Site'}
nf=set(m.loc[(m.Hugo_Symbol=='NF1')&m.Variant_Classification.isin(lofclass),'Tumor_Sample_Barcode'].map(key))
def ft(a,b):
 tab=[[len(a&b),len(a-b)],[len(b-a),len(prof-a-b)]]
 o,p=fisher_exact(tab,alternative='two-sided')
 return {'n_profiled':len(prof),'A_present':len(a),'B_present':len(b),'both':len(a&b),'A_only':len(a-b),'B_only':len(b-a),'neither':len(prof-(a|b)),'odds_ratio':o,'two_sided_p':p}
out={'BRAF_V600E_vs_NRAS_Q61':ft(v&prof,n&prof),'BRAF_V600E_vs_NF1_loss_of_function':ft(v&prof,nf&prof),'frequencies':{'BRAF_V600E':len(v&prof)/len(prof),'NRAS_Q61':len(n&prof)/len(prof),'NF1_loss_of_function':len(nf&prof)/len(prof)}}
json.dump(out,open('/app/analysis/tcga_driver_results.json','w'),indent=2)
print(json.dumps(out,indent=2))
