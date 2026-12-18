import gzip, pandas as pd, json
p='/app/analysis/data/gtex_v8_median_tpm.gct.gz'
with gzip.open(p,'rt') as f:
    f.readline(); hdr=f.readline().strip().split('\t'); df=pd.read_csv(f,sep='\t',dtype={'Name':str,'Description':str})
syms=set(df.Description)
print('shape',df.shape,'header fields',hdr[0],hdr[1])
for gene in ['SLC5A2','SLC5A1']:
    z=df[df.Description==gene].set_index('Description').drop(columns=['Name']).iloc[0].sort_values(ascending=False)
    out=pd.DataFrame({'tissue':z.index,'median_tpm':z.values})
    out.to_csv(f'/app/analysis/out/gtex_v8_{gene}_median_tpm.tsv',sep='\t',index=False)
    print('\n',gene,'n tissues',len(out),'positive >0.1',sum(out.median_tpm>0.1),'positive >1',sum(out.median_tpm>1))
    print(out.head(12).to_string(index=False))
    for sub in ['Kidney Cortex','Heart - Left Ventricle','Heart - Atrial Appendage','Liver','Small Intestine - Terminal Ileum']:
        q=out[out.tissue==sub]
        if len(q): print(sub,float(q.median_tpm.iloc[0]))
    med=out.median_tpm.median(); print('median_across_tissues',med,'max',out.median_tpm.max(),'max/median',out.median_tpm.max()/med)
