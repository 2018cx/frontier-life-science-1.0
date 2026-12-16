import sys; sys.path.insert(0,'/app/analysis')
import rda_stream as R, numpy as np, pandas as pd
d=R.load("/app/analysis/depmap/drug_sensitivity_21Q2.rda"); obj=list(d.values())[0]; cols=R.df_columns(obj)
def c2np(c):
    v=c.value
    return v.to_numpy() if isinstance(v,R.CharTable) else v
df=pd.DataFrame({k:c2np(v) for k,v in cols.items() if k in ("depmap_id","cell_line","compound","dependency","broad_id","name","dose","screen_id","phase")})
print(df.shape)
print(df.groupby("screen_id")["dose"].value_counts().head(20))
want=["imatinib","nilotinib","dasatinib","ponatinib","bosutinib","asciminib","saracatinib","bosutinib"]
sub=df[df["name"].str.lower().isin(want)]
print("\ncompounds found:",sub["name"].value_counts().to_dict())
print(sub.groupby(["name","screen_id"]).agg(n=("dependency","size"), doses=("dose",lambda s:sorted(set(s))), med=("dependency","median"), mn=("dependency","min")).to_string())
sub.to_csv("/app/analysis/depmap/drug_sensitivity_abl_tki.csv",index=False)
print("\noverall dependency distribution:", df["dependency"].describe())
