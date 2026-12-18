import sys,gzip,pandas as pd,numpy as np
sys.path.insert(0,"/app/analysis/scripts");from load_microarrays import read_matrix
from scipy import stats
import statsmodels.api as sm
x,m=read_matrix("/app/data/GSE13214/GSE13214_series_matrix.txt.gz")
m["region"]=np.where(m.title.str.contains("hippocampus"),"hippocampus","frontal")
m["rep"]=m.title.str.extract(r"rep(\d)").astype(int)[0]
m["person"]=m.title.str.extract(r"_(\d+)_(?:frontal|hippocampus)").iloc[:,0]
m["diagnosis"]=m.title.str.extract(r"^([a-zA-Z_]+)_\d+_").iloc[:,0]
with gzip.open("/app/data/GPL1930.annot.gz","rt") as f:
 for l in f:
  if l.startswith("ID\t"):a=pd.read_csv(f,sep="\t",names=l.rstrip().split("\t"),dtype=str,on_bad_lines="skip");break
# Dye-swap/scanned orientation: normalize replicate to average, separately evaluate reverse sign orientation (overall log ratio sign doesn't change staged paired slopes).
if "GLS" in set(a["Gene symbol"]):print("unexpected")
# Dye swap replicate: rep2's GEO matrix sample is reference source ch1, sample ch2 clinical, so ratio is opposite to rep1. Correct sign before average.
reverse=x.copy();reverse.loc[:,m.rep.to_numpy()==2]*=-1;reverse.columns=pd.MultiIndex.from_arrays([m.person,m.region,m.diagnosis]);reverse=reverse.T.groupby(level=[0,1,2]).mean().T
mis=list(set(m.person) - set(reverse.columns.get_level_values(0)));assert not mis
rows=[]
for gene in ["GFAP","SLC1A2","GLUL","CD68","GRIN1","GRIA1"]:
 probes=a.loc[a["Gene symbol"].eq(gene),"ID"]
 for p in probes:
  if p not in reverse.index:continue
  for region in ["frontal","hippocampus"]:
   mask=reverse.columns.get_level_values(1)==region
   mm=reverse.columns[mask].to_frame(index=False);mm.columns=["person","region","diagnosis"]
   md=m.drop_duplicates(["person","region"]).set_index(["person","region"]).reindex(zip(mm.person,mm.region))
   md["braak_num"]=md.braak.str.extract(r"braak: (\d+)").iloc[:,0].astype(int) if False else md.braak.str.extract(r"^(\d+)").iloc[:,0].astype(int)
   md["age_num"]=md.braak.str.extract(r"Age: (\d+)").iloc[:,0].astype(int);md["female"]=md.braak.str.extract(r"Gender: (\w+)").iloc[:,0].str.lower().eq("female").astype(int)
   y=reverse.loc[p,mask].values
   fit=sm.OLS(y,sm.add_constant(md[["braak_num","age_num","female"]])).fit()
   row=dict(gene=gene,probe=p,region=region,n=len(y),n_donor=len(set(mm.person)),beta=fit.params.braak_num,p=fit.pvalues.braak_num,rho=stats.spearmanr(y,md.braak_num).statistic,rho_p=stats.spearmanr(y,md.braak_num).pvalue)
   for group in ["normal brain","normal_brain","pathologic_Alzheimer","definitive_Alzheimer"]:
    if group in set(mm.diagnosis):row[group]=y[mm.diagnosis.to_numpy()==group].mean()
   print(row,flush=True);rows.append(row)
r=pd.DataFrame(rows);r.to_csv("/app/analysis/outputs/GSE13214_factorized.tsv",sep="\t",index=False)
print("GLS probe count",sum(a["Gene symbol"].eq("GLS")),flush=True)
