from regional import *
D={t:pd.read_table('tables/'+t+('.tsv' if t in traits else '.38.tsv')) for t in [traits[0],traits[3],'icd10-J45-both_sexes','categorical-20002-both_sexes-1111']};out=[]
for f in sorted(Path('tables').glob('*.cc.tsv')):
 q=pd.read_table(f,skiprows=3,names='id chr pos ref alt variant n maf p b s t ac an r2 obj gene tpm rs'.split());q=q[q.gene==gene].drop_duplicates(['id']+K)
 for tr,d in D.items():
  m=d.merge(q,on=K);m=m[(m.maf>.01)&(m.af_alt.between(.01,.99))&(m.s>0)&(m.sebeta>0)&(m.ac/m.an-m.af_alt).abs().lt(.20)]
  for k,a in m.groupby('id'):
   x=abf(a.beta,a.sebeta,.20);y=abf(a.b,a.s,.15);pp=coloc(x,y);t=a.loc[y.idxmax()];out.append([tr,f.name[:9],k,len(a),t.pos,t.p,t.b,t.pval,pp[3],pp[4],coloc(x,y,1e-6)[4]])
d=pd.DataFrame(out,columns='trait data id n topQ p b GWAS H3 H4 strict'.split());d.to_csv('tables/isoform.tsv',sep='\t',index=False);print(d.groupby('trait').H4.agg(['max','size']));print(d.sort_values('H4',ascending=False).head(10).to_string(index=False))
