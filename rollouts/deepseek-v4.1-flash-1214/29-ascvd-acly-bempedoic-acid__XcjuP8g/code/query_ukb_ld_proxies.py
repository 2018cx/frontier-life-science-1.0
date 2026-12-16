import sys,requests,json,time,math; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# All selected GTEx ACLY cis-eQTL associations, pick top variants and query Ensembl LD against candidate and common SNPs.
x=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json'))
# GTEx p values over all tissues; choose lead with strongest eQTL in artery
for tissue in ['Artery_Coronary','Artery_Tibial','Artery_Aorta']:
 a=sorted([z for z in x if z['tissueSiteDetailId']==tissue],key=lambda z:z['pValue'])
 print(tissue,len(a),a[:3])
