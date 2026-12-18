import pandas as pd
wanted=[("Artery - Aorta",23.0314),("Artery - Coronary",26.3302),("Artery - Tibial",23.2078),("Whole Blood",0.0249337)]
d=pd.read_table("analysis/outputs/gtex_median_TPM.tsv",sep="\t").set_index("Name")
for tissue,val in wanted: assert abs(float(d.loc["CACNA1C",tissue])-val)<1e-9
print(d.loc[["CACNA1C","CACNA1S","KCNMA1"],["Artery - Aorta","Artery - Coronary","Artery - Tibial","Heart - Left Ventricle","Muscle - Skeletal","Whole Blood","Liver"]].to_string())
