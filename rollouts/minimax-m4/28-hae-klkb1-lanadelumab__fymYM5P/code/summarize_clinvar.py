import pandas as pd,re,json
D=pd.read_csv('/app/analysis/tables/clinvar_hae_genes.tsv',sep='\t',dtype=str).fillna('')
def info(x,k):
    for z in x.split(';'):
        if z.startswith(k+'='): return z[len(k)+1:]
    return ''
for k in ['CLNDN','CLNSIG','CLNREVSTAT','MC','CLNHGVS','CLNVC','ORIGIN','AF_EXAC','AF_TGP','RS','CLNDISDB','CLNSIGSCV']:
    D[k]=D.INFO.map(lambda x: info(x,k))
D['angio']=D.CLNDN.str.contains(r'angioedema|angio-edema',case=False,regex=True)
D['plp']=D.CLNSIG.str.contains(r'Pathogenic|Likely_pathogenic',case=False,regex=True) & ~D.CLNSIG.str.contains('Conflicting',case=False,regex=False)
D['reviewed']=D.CLNREVSTAT.str.startswith('criteria_provided') & ~D.CLNREVSTAT.str.contains('conflicting',case=False,regex=False)
D['multi_no_conflict']=D.CLNREVSTAT.eq('criteria_provided,_multiple_submitters,_no_conflicts')
rows=[]
for g in ['KLKB1','SERPING1','F12','PLG','KNG1','ANGPT1','MYOF','HS3ST6']:
 d=D[D.matched_genes.str.contains(g)]
 a=d[d.angio]
 rows.append(dict(gene=g,total_records=len(d),angio_records=len(a),angio_plp=int(a.plp.sum()),angio_plp_reviewed=int((a.plp&a.reviewed).sum()),angio_plp_multi_no_conflict=int((a.plp&a.multi_no_conflict).sum()),angio_conflicting=int(a.CLNSIG.str.contains('Conflicting').sum())))
out=pd.DataFrame(rows)
out.to_csv('/app/analysis/tables/clinvar_summary.tsv',sep='\t',index=False)
print(out.to_string(index=False))
# KLKB1 prekallikrein deficiency
k=D[D.matched_genes.str.contains('KLKB1')]
pk=k[k.CLNDN.str.contains('prekallikrein',case=False)]
print('\nKLKB1 prekallikrein records',len(pk),'P/LP',int(pk.plp.sum()),'reviewed P/LP',int((pk.plp&pk.reviewed).sum()))
print(pk.groupby(['CLNSIG','CLNREVSTAT']).size().to_string())
