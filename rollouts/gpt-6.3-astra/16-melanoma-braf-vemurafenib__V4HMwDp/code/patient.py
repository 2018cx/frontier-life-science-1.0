import tarfile,pandas as pd,scipy.stats as st
with tarfile.open('sk12.gz','r|gz') as t:
 for f in t:
  if f.name.endswith('/data_mutations.txt'):
   h=t.extractfile(f);cols=h.readline().decode().strip().split('\t');print(cols[:40],flush=True);ix=[cols.index(c) for c in ('Tumor_Sample_Barcode','Hugo_Symbol','HGVSp_Short','Variant_Classification')];a=[]
   for l in h:
    v=l.decode().split('\t');a.append([v[i] for i in ix])
   break
x=pd.DataFrame(a,columns=['id','gene','aa','type']);x.id=x.id.str[:12];b=x[x.gene=='BRAF'];print(b.aa.value_counts().head(8));e=set(b[b.aa=='p.V600E'].id);e-=set(b[b.aa.str.startswith('p.V600',na=False) & (b.aa!='p.V600E')].id);n=set(x[(x.gene=='NRAS') & x.aa.isin(['p.Q61K','p.Q61R','p.Q61L','p.Q61H'])].id);print(len(x),x.id.nunique(),len(e),len(n),len(e&n));print(st.fisher_exact([[len(e&n),len(e-n)],[len(n-e),x.id.nunique()-len(e|n)]]));x[x.gene.isin(['BRAF','NRAS'])].to_csv('hotspots.csv',index=False)
