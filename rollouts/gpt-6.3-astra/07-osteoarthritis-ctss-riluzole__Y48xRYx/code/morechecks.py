from bulk import *
a=pd.read_csv('129147series.gz',sep='\t',comment='!',index_col=0)
for i in ['11719554_at','11749589_x_at']:
 x=a.loc[i].values;y=x[:9]-x[10:];print(i,y, y.mean(),wilcoxon(y))
x=pd.read_csv('stage.csv');x=x.dropna(subset=['Cluster']);print(x.groupby('Cluster').apply(lambda d:pd.Series({'immune':((d[imm]>0).sum(axis=1)>=2).sum(),'CTSSimmune':d.loc[(d[imm]>0).sum(axis=1)>=2,'CTSS'].sum(),'ctss':d.CTSS.sum()}),include_groups=False));print(x.nlargest(6,'CTSS')[['Unnamed: 0','CTSS','Cluster']+imm+['ACAN','COL2A1']].to_string(index=False))
print('stage all markers',((x[['COL2A1','ACAN','SOX9','COMP','COL9A1']]>0).sum(axis=1)>=2).sum());print('OA sum',x.CTSS.sum(),(x.CTSS>0).sum());print('ril')
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
for k in ['ril','n0','n1','n3']:
 m=Chem.MolFromSmiles(open(k+'.pdbqt').readline().split()[2]);print(k,Chem.MolToSmiles(m),rdMolDescriptors.CalcMolFormula(m),m.GetNumHeavyAtoms(),np.median([float(open(f'{k}_{j}.pdbqt').readlines()[1].split()[3]) for j in [17,71,91]]))
