from bulk import *
a,u=read_geo(raw/'gse1297.gz'); b,v=read_geo(raw/'GSE28146.gz');
for z in (a,b): z['id']=z['!Sample_title'].str.extract(r'(\d+)$',expand=False);z.set_index('id',inplace=True)
print('same donor identifiers',len(a.index.intersection(b.index)),'n',len(a),len(b),'unmatched',a.index.difference(b.index).to_list(),b.index.difference(a.index).to_list());
xb=gene_data(np.log2(v.clip(lower=1)),probe_map('gpl570.soft','Gene Symbol')); b['GLS']=xb.GLS.to_numpy()
for k in ['braak','pmi','nft']:b[k]=pd.to_numeric(a[k].reindex(b.index));
b['age']=pd.to_numeric(b.age.str.split().str[0]); print_fit('FFPE CA1 GLS at matched Braak stage',b,'GLS ~ braak + age + C(sex) + pmi','braak'); b['GLSor']=pd.read_csv(tab/'meta1297_CA1.tsv',sep='\t').set_index('ref_#').GLS.reindex(b.index.astype(int)).to_numpy(); z=b.dropna();print('cross assay rho',spearmanr(z.GLS,z.GLSor));
