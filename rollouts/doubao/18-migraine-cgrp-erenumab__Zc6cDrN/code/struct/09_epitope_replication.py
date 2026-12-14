import pandas as pd
a=pd.read_csv('/app/analysis/struct/copy_HLCR_contacts.csv')
b=pd.read_csv('/app/analysis/struct/copy_hlcr_contacts.csv')
a=a[(a.side=='epitope') & a.unp_res.notna()]; b=b[(b.side=='epitope') & b.unp_res.notna()]
A=set(zip(a.chain.str.upper(),a.unp_res.astype(int))); B=set(zip(b.chain.str.upper(),b.unp_res.astype(int)))
Ac=set(zip(a[a.min_dist<=3.5].chain.str.upper(),a[a.min_dist<=3.5].unp_res.astype(int)))
Bc=set(zip(b[b.min_dist<=3.5].chain.str.upper(),b[b.min_dist<=3.5].unp_res.astype(int)))
rows=[
 dict(set='mapped epitope (all distances)', copy1=len(A), copy2=len(B), shared=len(A&B), jaccard=round(len(A&B)/len(A|B),3)),
 dict(set='core epitope (<=3.5 A)', copy1=len(Ac), copy2=len(Bc), shared=len(Ac&Bc), jaccard=round(len(Ac&Bc)/len(Ac|Bc),3))]
out=pd.DataFrame(rows); out.to_csv('/app/analysis/struct/epitope_replication.csv',index=False)
print(out.to_string(index=False))
