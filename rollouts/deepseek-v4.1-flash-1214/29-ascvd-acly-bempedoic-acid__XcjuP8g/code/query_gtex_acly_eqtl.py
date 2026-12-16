import sys,requests,json,time,os,hashlib; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
from tabix_remote import iter_region
idx=open('/app/data/raw/gtex_artery_coronary.tbi','rb').read()
u='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/Artery_Coronary.tsv.gz'
rows=[]
for f in iter_region(u,None,'17',41866908,41930551,limit=None,tbi_data=idx):
 if f[5].split('.')[0]=='ENSG00000131473': rows.append(f)
print('ACLY rows',len(rows))
print('\n'.join('\t'.join(r) for r in rows[:5]))
# Sort by p-value and show top 20
rows2=sorted(rows,key=lambda r:float(r[2]))
print('TOP20')
for r in rows2[:20]: print(r[0],r[2],r[7],r[8],r[9],r[10],r[11],r[14],r[15],r[17])
hdr=['variant','r2','pvalue','molecular_trait_object_id','molecular_trait_id','maf','gene_id','median_tpm','beta','se','an','ac','chromosome','position','ref','alt','type','rsid']
open('/app/data/raw/gtex_artery_coronary_acly.tsv','w').write('\t'.join(hdr)+'\n'+'\n'.join('\t'.join(r) for r in rows2)+'\n')
