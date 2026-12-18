import pandas as pd,gzip,glob,os
x=pd.read_csv('/app/analysis/out/gtex_XDH_independent.tsv',sep=':',header=None,names=['file','rest'])
# reparse exact variant list
vs=set()
for line in open('/app/analysis/out/gtex_XDH_independent.tsv'):
 fn,rest=line.rstrip().split(':',1); vs.add(rest.split('\t')[6])
# gene map
m={}
with gzip.open('/app/data/gtex/gene_median_tpm.gct.gz','rt') as f:
 f.readline();f.readline()
 for l in f:
  a=l.split('\t');m[a[0].split('.')[0]]=a[1]
rows=[]
for fn in glob.glob('/app/data/gtex/GTEx_Analysis_v8_eQTL_independent/*.gz'):
 tissue=os.path.basename(fn).replace('.v8.independent_eqtls.txt.gz','')
 with gzip.open(fn,'rt') as f:
  h=f.readline().rstrip().split('\t')
  for l in f:
   a=l.rstrip().split('\t'); v=a[h.index('variant_id')]
   if v in vs:
    gid=a[0]; rows.append((tissue,v,gid,m.get(gid.split('.')[0],gid),a[h.index('slope')],a[h.index('slope_se')],a[h.index('pval_nominal')]))
out=pd.DataFrame(rows,columns=['tissue','variant','gene_id','gene','slope','se','p'])
out.to_csv('/app/analysis/out/eqtl_same_variant_associations.tsv',sep='\t',index=False)
print('Exact variant-gene associations across all tissues:',len(out),'unique genes',out.gene.nunique())
print(out[out.gene!='XDH'].sort_values(['tissue','gene']).to_string(index=False))
