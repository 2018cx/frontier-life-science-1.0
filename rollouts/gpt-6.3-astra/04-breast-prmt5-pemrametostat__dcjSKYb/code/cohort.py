import pandas as pd,numpy as np,glob,hashlib,json
from scipy.stats import spearmanr,mannwhitneyu
meta=pd.read_csv('Model.csv',index_col=0);a=meta.query('OncotreeLineage=="Breast"')[['PatientID','CellLineName','LegacySubSubtype']].join(pd.read_csv('lfc.csv',index_col=0).iloc[:,-4:]);a['ER']=a.LegacySubSubtype.str[:5]
def read(pre,gs):
 k=glob.glob(pre+'*.csv.tmp')[0];assert hashlib.file_digest(open(k,'rb'),'md5').hexdigest()==next(x['computed_md5'] for x in json.load(open('fig'))['files'] if x['name']==k[:-4]),k
 df=pd.read_csv(k,usecols=lambda x:x.startswith('Unnamed') or x.split(' ')[0] in gs,index_col=0);df.columns=df.columns.str.split(' ').str[0];print(k,'MD5 OK',df.shape);return df
a=a.join(read('OmicsSomatic',['RB1']).rename(columns={'RB1':'mut'}));print(a.dropna(subset=['raw']).groupby(['ER','mut'],dropna=False).raw.agg(['size','median']));print(a.query('mut>0')[['CellLineName','ER','raw']])
