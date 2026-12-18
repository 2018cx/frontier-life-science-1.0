import pandas as pd
T=pd.read_excel('analysis/data/davis_supplement_S5.xls')
A=pd.read_excel('analysis/data/davis_supplement_S3.xls')
S=pd.read_excel('analysis/data/davis_supplement_S6.xls')
q=T.merge(A[['Kinase','Mutant','Kinase Group']],on='Kinase')
nonmut=q[(q.Mutant=='NO') & (q['Kinase Group']!='Lipid') & (q['Kinase Group']!='Atypical')]
print('CANONICAL_ROWS',len(nonmut),'EXCLUDED_ROWS_TABLE4_TOTAL',len(q)-len(nonmut))
for threshold,sourcecol in [(300,'S(300nM)'),(3000,'S(3uM)')]:
    hits=int(nonmut.loc[nonmut.Imatinib.notna(),'Imatinib'].lt(threshold).sum())
    print('CANONICAL_S',threshold,hits,len(nonmut),hits/len(nonmut),'SOURCE',S.loc[S.Compound.eq('Imatinib'),sourcecol].iloc[0])
print('ALL_PANEL_S100',(q.Imatinib<100).sum(),len(q),(q.Imatinib<100).sum()/len(q))
print('EXCLUDED_ATYPICAL_ROWS',len(q[q['Kinase Group'].eq('Atypical')]))
