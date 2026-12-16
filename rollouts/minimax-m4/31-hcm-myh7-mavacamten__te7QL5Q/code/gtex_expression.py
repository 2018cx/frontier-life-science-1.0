"""Extract MYH7 median TPM across GTEx tissues."""
import gzip,pandas as pd,json
p='/app/data/gtex_gene_median_tpm.gct.gz'
with gzip.open(p,'rt') as f:
    header=f.readline().rstrip('\n').split('\t')
    dims=f.readline().rstrip('\n').split('\t')
    cols=f.readline().rstrip('\n').split('\t')
    row=None
    for line in f:
        x=line.rstrip('\n').split('\t')
        if len(x)>1 and x[1]=='MYH7': row=x; break
assert row is not None
vals=pd.DataFrame({'tissue':cols[2:],'median_TPM':pd.to_numeric(row[2:])})
vals=vals.sort_values('median_TPM',ascending=False)
vals.to_csv('/app/data/gtex_MYH7_median_tpm.tsv',sep='\t',index=False)
out={'gene':row[1],'ensembl':row[0],'n_tissues':len(vals),'heart_left_ventricle_TPM':float(vals.loc[vals.tissue=='Heart - Left Ventricle','median_TPM'].iloc[0]),'heart_atrial_appendage_TPM':float(vals.loc[vals.tissue=='Heart - Atrial Appendage','median_TPM'].iloc[0]),'skeletal_muscle_TPM':float(vals.loc[vals.tissue=='Muscle - Skeletal','median_TPM'].iloc[0]),'median_all_tissues_TPM':float(vals.median_TPM.median()),'max_tissue':vals.iloc[0].to_dict(),'min_tissue':vals.iloc[-1].to_dict()}
print(json.dumps(out,indent=2)); json.dump(out,open('/app/data/gtex_MYH7_summary.json','w'),indent=2)
print(vals.head(12).to_string(index=False))
