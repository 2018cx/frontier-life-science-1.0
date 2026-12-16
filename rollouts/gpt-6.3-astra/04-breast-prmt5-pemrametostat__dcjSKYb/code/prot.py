exec(open('cn.py').read().split(';print(a[')[0])
with open('protein_quantification') as f:pr=pd.read_csv(io.StringIO(next(f)+next(x for x in f if x.startswith('RB1|'))),sep='\t',index_col=0).T
pr=pr.join(pd.read_csv('clinical_sample',sep='\t',comment='#',index_col=0).DEPMAPID).set_index('DEPMAPID');pr.columns=['RBprotein'];pr.to_csv('rbprotein.csv');a=a.join(pr);print(a[a.RBprotein.notna()][['CellLineName','LegacySubSubtype','cn','RBprotein','raw']].sort_values('RBprotein').round(2).to_string());print(pr.describe())
