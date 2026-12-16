exec(open('cohort.py').read().split('a=a.join')[0]);e=read('OmicsExpression',['RB1','ESR1','MTAP']);e.to_csv('expression.csv');a=a.join(e).join(pd.read_csv('rnai.csv',index_col=0)).join(pd.read_csv('breast.csv',index_col=0)[['PRMT5','delta']]).join(pd.read_csv('copy.csv',index_col=0));a.to_csv('joined.csv');print(a.query('ER=="ERpos"')[['CellLineName','RB1','ESR1','PRMT5','rnaPRMT5','cn']].round(3));print(a.query('ER=="ERpos" and PRMT5==PRMT5').RB1.describe());
for g in ['PRMT5','delta','rnaPRMT5']:
 for mode in ['ER=="ERpos"','ESR1>=3']:
  t=a.query(mode).dropna(subset=[g,'RB1']).groupby('PatientID').median(numeric_only=True);print(mode,g,len(t),t.RB1.min(),spearmanr(t.RB1,t[g]))
