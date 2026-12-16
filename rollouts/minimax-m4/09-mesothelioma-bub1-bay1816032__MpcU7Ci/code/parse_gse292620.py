import gzip,glob,os,re
import pandas as pd,numpy as np
from scipy import stats
# build gene map from GENCODE GTF
gtf='/app/analysis/gencode.v39.primary_assembly.annotation.gtf.gz'
mp={}
with gzip.open(gtf,'rt',errors='replace') as h:
 for l in h:
  if l.startswith('#'): continue
  f=l.rstrip('\n').split('\t')
  if len(f)<9 or f[2]!='gene': continue
  a=f[8]
  gid=re.search(r'gene_id "([^"]+)"',a); name=re.search(r'gene_name "([^"]+)"',a)
  if gid: mp[gid.group(1).split('.')[0]]=name.group(1) if name else gid.group(1)
print('gene map',len(mp))
# parse each counts file
allrows=[]
for f in sorted(glob.glob('/app/analysis/GSE292620_*_counts.txt.gz')):
 cell=os.path.basename(f).split('_')[1]
 with gzip.open(f,'rt',errors='replace') as h:
  lines=h.readlines()
 header=lines[1].rstrip('\n').split('\t')
 # count columns after Length
 cols=header[6:]
 print(cell,header,cols)
 for l in lines[2:]:
  v=l.rstrip('\n').split('\t')
  if len(v)<len(header): continue
  gid=v[0].split('.')[0]
  allrows.append([cell,gid,mp.get(gid,gid)]+[int(x) if x.strip() else 0 for x in v[6:10]])
cols=['cell','gene_id','gene_name']+sum([[f'{c}_g5_1',f'{c}_g5_2',f'{c}_Ren_1',f'{c}_Ren_2'] for c in ['H2052','H2452','H28']],[])
# rows are per cell, so create wide by gene/cell
df=pd.DataFrame(allrows,columns=['cell','gene_id','gene_name','g5_1','g5_2','Ren_1','Ren_2'])
df.to_csv('/app/analysis/gse292620_counts_long.csv',index=False)
print(df.head(),df.shape)
# make per-cell count matrices and normalized logCPM
for cell,sub in df.groupby('cell'):
 sub=sub.set_index('gene_name')
 # collapse duplicate symbols by sum
 mat=sub[['g5_1','g5_2','Ren_1','Ren_2']].astype(float)
 mat=mat.groupby(level=0).sum()
 lib=mat.sum(axis=0)
 cpm=mat.div(lib,axis=1)*1e6
 logcpm=np.log2(cpm+1)
 logcpm.to_csv(f'/app/analysis/gse292620_{cell}_logcpm.csv')
 print('\n',cell,'lib',lib.to_dict(),'genes',mat.shape)
 genes=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','SGO1','SGO2','CDC20','CCNB1','CCNA2','CDKN1A','AURKA','AURKB','PLK1','CENPE','CENPF','NDC80','NUF2','SPC24','SPC25','ZWINT','KNTC1','TTK','PTTG1','ESPL1','PDS5A','PDS5B','MKI67','PCNA','TP53','CDK1','CDK2','BUB1BP1','MAD2L2','CENPA','CENPB','CENPC','CENPT','CENPU','CENPW','CENPX','CENPJ','KIF11','KIF23','RPS6','ACTB','GAPDH']
 present=[g for g in genes if g in logcpm.index]
 print(logcpm.loc[present].round(3).to_string())
 # differential simple mean log2FC KO-control per gene
 ko=logcpm[['g5_1','g5_2']].mean(axis=1); ct=logcpm[['Ren_1','Ren_2']].mean(axis=1); lfc=ko-ct
 # moderated-ish t on logcpm
 out=pd.DataFrame({'KO_mean':ko,'control_mean':ct,'log2FC':lfc})
 out.to_csv(f'/app/analysis/gse292620_{cell}_lfc.csv')
 print('BUB1 lfc',lfc.get('BUB1'),'BUB1B',lfc.get('BUB1B'))
