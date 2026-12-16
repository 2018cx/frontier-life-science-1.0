from data import *
d={i+'soft':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE'+i+'&targ=all&form=text&view=full' for i in ['211726','147333','261706','197289']}
for i in ('261706','197289'):
 for a in B(open(i),'html.parser').select('a'):
  f=a.get('href','')
  if re.search('snRNA-seq_human|261706_RAW',f):d[f]='https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE'+i+'&format=file&file='+f.replace('_','%5F').replace('.','%2E')
d['ann.gz']='https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&file=Human.GRCh38.p13.annot.tsv.gz';d['cell']='https://api.cellxgene.cziscience.com/curation/v1/datasets';d['cp.sdf']='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/chlorphenamine/SDF';d['y.sdf']='https://files.rcsb.org/ligands/download/Y5E_ideal.sdf'
for k,v in batch(d).items():print(k,len(v),v[:40])
