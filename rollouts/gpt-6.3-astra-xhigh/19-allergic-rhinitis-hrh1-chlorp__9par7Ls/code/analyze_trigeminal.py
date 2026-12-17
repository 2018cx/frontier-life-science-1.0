import pandas as pd,numpy as np
p='/app/analysis/GSE101984_cells.csv.gz'; d=pd.read_csv(p,compression='gzip')
d=d.set_index('GENE').drop(columns=['Unnamed: 0']); genes={g:d.loc[g].to_numpy() for g in ['Hrh1','Hrh2','Hrh3','Trpv1','Scn10a','Tac1','Calca'] if g in d.index}
# binary detection (raw UMI counts in this matrix)
scn=genes['Scn10a']>0; tac=genes['Tac1']>0; cal=genes['Calca']>0; neuronal=scn|tac|cal
rows=[]
for subset,name in [(np.ones(len(scn),bool),'all_cells'),(scn,'Scn10a_pos'),(neuronal,'sensory_marker_union'),(tac,'Tac1_pos'),(cal,'Calca_pos')]:
 for gene,x in genes.items():
  rows.append({'subset':name,'gene':gene,'n_cells':int(subset.sum()),'detected':int((x[subset]>0).sum()),'fraction_detected':float((x[subset]>0).mean()),'total_counts':int(x[subset].sum()),'median_nonzero':float(np.median(x[subset][x[subset]>0])) if (x[subset]>0).any() else 0})
out=pd.DataFrame(rows);out.to_csv('/app/analysis/GSE101984_marker_coexpression.tsv',sep='\t',index=False)
print(out[out.gene.isin(['Hrh1','Hrh2','Hrh3'])].to_string(index=False))
# overlap Hrh1 with canonical markers
for g in ['Hrh1','Hrh2','Hrh3']:
 print(g,'vs Scn10a Jaccard', ((genes[g]>0)&scn).sum()/((genes[g]>0)|scn).sum(), 'overlap',int(((genes[g]>0)&scn).sum()))
