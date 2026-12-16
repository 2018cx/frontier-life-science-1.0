import requests,concurrent.futures,pandas as pd
x=pd.read_csv('pug_summary.raw',usecols=['AID','Target Accession']);ids=x[x['Target Accession'].isin(['P29597','P23458','O60674','P52333'])].AID.unique()
def f(i):
 try:
  r=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{i}/description/JSON',timeout=15);a=r.json()['PC_AssayContainer'][0]['assay']['descr'];return int(i),a.get('aid_source',{}).get('db',{}).get('name','missing')
 except Exception as e:return int(i),type(e).__name__
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as p:
 y=pd.DataFrame(p.map(f,ids),columns=['AID','source']);y.to_csv('tables/pubchem_assay_provenance.tsv',sep='\t',index=False);print(y.source.value_counts().to_string());print(y[y.source!='ChEMBL'].to_string(index=False));
