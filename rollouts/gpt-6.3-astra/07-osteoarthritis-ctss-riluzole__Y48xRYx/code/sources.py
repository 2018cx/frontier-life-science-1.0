from fetch import *
import glob,gzip,re,hashlib
inputs={'ctss':'https://rest.uniprot.org/uniprotkb/P25774.json','ril.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/5070/SDF','2FZ.sdf':'https://files.rcsb.org/ligands/download/2FZ_ideal.sdf','4P6G.pdb':'https://files.rcsb.org/download/4P6G.pdb','vina':'https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64','gpl.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6947/annot/GPL6947.annot.gz','gpl15.txt':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL15207&targ=self&form=text&view=full','114soft.gz':geo(114007,'soft/GSE114007_family.soft.gz')}
for i in [104782,169454,57218,129147]:inputs[str(i)+('mat.gz' if i in [104782,169454] else 'series.gz')]=geo(i,f'matrix/GSE{i}_series_matrix.txt.gz')
for f in glob.glob('webGSE*xlsx')+glob.glob('GSE104*UMI*'):inputs[f]=geo(f.split('GSE')[1][:6])+f.removeprefix('web')
for l in gzip.open('169454mat.gz','rt'):
 if l.startswith('!Sample_supplementary_file_'):
  for u in re.findall('ftp://([^"]+)',l):
   if 'filtered_matrix' in u or 'filtered_features' in u:inputs[u.split('/')[-1]]='https://'+u
for f in glob.glob('pdb/*'):inputs[f]='https://files.rcsb.org/download/'+f.split('/')[-1]
with open('sources.tsv','w') as h:
 for f,url in inputs.items():
  with open(f,'rb') as r:print(f,url,hashlib.file_digest(r,'sha256').hexdigest(),sep='\t',file=h)
