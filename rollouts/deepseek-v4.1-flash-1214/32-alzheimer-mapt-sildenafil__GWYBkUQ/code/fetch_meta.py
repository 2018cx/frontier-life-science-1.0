import sys,requests,os
sys.path.insert(0,'/app/analysis');import netpatch
for acc in ['GSE254742','GSE106241','GSE300610','GSE110256','GSE259298','GSE327289','GSE317746']:
 rel=acc[:-3]+'nnn/'+acc+'/matrix/'+acc+'_series_matrix.txt.gz'
 u='https://ftp.ncbi.nlm.nih.gov/geo/series/'+rel
 out=f'/app/data/raw/{acc}_series_matrix.txt.gz'
 r=requests.get(u,timeout=120);print(acc,r.status_code,len(r.content));open(out,'wb').write(r.content)
