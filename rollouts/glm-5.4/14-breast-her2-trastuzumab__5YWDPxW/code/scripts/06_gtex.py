import pandas as pd,numpy as np,json
OUT="/app/analysis/tables"
g=pd.read_csv("/app/data/raw/gtex/GTEx_gene_median_tpm.gct.gz",sep="\t",skiprows=2)
g["Description"]=g.Description.str.split(".").str[0]; e=g[g.Name.str.split(".").str[0]=="ENSG00000141736"].iloc[0]
v=e.drop(["Name","Description"]).astype(float).sort_values(ascending=False)
print("GTEx v8 ERBB2 median TPM by tissue (n=%d tissues):"%len(v)); print(v.round(1).to_string())
print("Breast:",v.get("Breast - Mammary Tissue"),"; rank of breast among tissues:",int((v>v.get("Breast - Mammary Tissue")).sum())+1,"of",len(v))
v.rename("ERBB2_median_tpm").to_csv(OUT+"/gtex_erbb2_by_tissue.csv")
json.dump({"n_tissues":int(len(v)),"breast":float(v.get("Breast - Mammary Tissue")),"max_tissue":str(v.index[0]),"max":float(v.iloc[0]),"min":float(v.iloc[-1]),"n_tissues_gt_breast":int((v>v.get("Breast - Mammary Tissue")).sum())},open(OUT+"/gtex_erbb2_summary.json","w"))
