import gzip,glob,json,re
import pandas as pd
from scipy.stats import fisher_exact

def load(project):
 rows=[]; samples=set()
 for p in glob.glob(f'/app/analysis/data/gdc_{project}/*.maf.gz'):
  with gzip.open(p,'rt') as f:
   hdr=None
   for ln in f:
    if ln.startswith('#'):continue
    z=ln.rstrip('\n').split('\t')
    if hdr is None:hdr=z;continue
    rows.append(dict(zip(hdr,z)))
 for r in rows:samples.add(r['Tumor_Sample_Barcode'])
 df=pd.DataFrame(rows).drop_duplicates(['Tumor_Sample_Barcode','Chromosome','Start_Position','End_Position','Reference_Allele','Tumor_Seq_Allele2'])
 return df,samples

def codon_pos(r):
 s=str(r.get('HGVSp_Short',''))
 m=re.search(r'[A-Z*](\d+)[A-Z*]',s)
 return int(m.group(1)) if m else None

def summary(project,total_files):
 d,samples=load(project)
 def has(mask):return set(d.loc[mask,'Tumor_Sample_Barcode']) & samples
 braf_e=d.Hugo_Symbol.eq('BRAF') & d.Chromosome.eq('chr7') & d.Start_Position.astype(str).eq('140753336') & d.Reference_Allele.eq('A') & d.Tumor_Seq_Allele2.eq('T')
 # GDC's current transcript numbers this codon as 640; the genomic call is canonical BRAF V600E.
 braf_act=d.Hugo_Symbol.eq('BRAF') & d.HGVSp_Short.isin(['p.V640E','p.V640K','p.V640D','p.V640R'])
 nras_act=d.Hugo_Symbol.eq('NRAS') & d.HGVSp_Short.map(lambda x: codon_pos({'HGVSp_Short':x}) in [12,13,59,61,117,146])
 # Alternative codon parsing above is corrected below using direct protein_position.
 nras_act=d.Hugo_Symbol.eq('NRAS') & pd.to_numeric(d.Protein_position.str.split('/').str[0],errors='coerce').isin([12,13,59,61,117,146])
 kras_act=d.Hugo_Symbol.eq('KRAS') & pd.to_numeric(d.Protein_position.str.split('/').str[0],errors='coerce').isin([12,13,59,61,117,146])
 b=has(braf_e);ba=has(braf_act);n=has(nras_act);k=has(kras_act)
 # mutation burden per observed sample; files with no mutations are not represented in MAF rows.
 burden=d[~d.Variant_Classification.isin(['Silent','Intron','3\'UTR','5\'UTR','3\'Flank','5\'Flank','RNA','IGR'])].groupby('Tumor_Sample_Barcode').size().to_dict()
 print(f'PROJECT {project}')
 print('manifest files/denominator',total_files,'unique mutation-bearing tumor barcodes',len(samples),'unique variant rows',len(d))
 print(f'BRAF V600E unique samples {len(b)}; BRAF activating hotspot {len(ba)}; NRAS hotspot {len(n)}; KRAS hotspot {len(k)}')
 print('BRAF V600E of BRAF activating',len(b),len(ba))
 print('BRAF-V600E among BRAF-activating' if len(ba) else '')
 print('burden median among V600E vs no V600E',pd.Series([burden.get(x,0) for x in samples if x in b]).median(),pd.Series([burden.get(x,0) for x in samples if x not in b]).median())
 # two-sided Fisher mutual exclusivity BRAF hotspot vs NRAS hotspot
 both=len(ba&n); a=both;bb=len(ba)-both;c=len(n)-both;dd=total_files-bb-c-a
 OR,p=fisher_exact([[a,bb],[c,dd]])
 print(f'BRAFact x NRASact contingency both/BRAFonly/NRASonly/neither {a} {bb} {c} {dd}; OR={OR:.3g} FisherP={p:.3g}')
 return d,samples,b,ba,n,burden

sk,dsk,b,ba,n,burden=summary('TCGA-SKCM',472)
uv,duv,buv,bauv,nuv,burdenu=summary('TCGA-UVM',80)
for label,keya,keyb in [('V600E',len(b),len(buv)),('any BRAF activating hotspot',len(ba),len(bauv))]:
 table=[[keya,len(dsk)-keya],[keyb,len(duv)-keyb]]
 OR,p=fisher_exact(table)
 print('SKCM vs UVM',label,table,'OR',OR,'p',p)
# UV-signature proxy: fraction of SNVs that are C>T or G>A, compare V600E+ and V600E- within SKCM.
snv=sk[sk.Variant_Type.eq('SNP')].copy()
snv['uvprox']=((snv.Reference_Allele.isin(['C','G'])) & (snv.Tumor_Seq_Allele2.isin(['T','A']))).astype(int)
fr=snv.groupby('Tumor_Sample_Barcode').uvprox.agg(['mean','count'])
from scipy.stats import mannwhitneyu
v=set(fr.index)&b;nv=set(fr.index)-b
x=fr.loc[list(v),'mean'];y=fr.loc[list(nv),'mean']
u,p=mannwhitneyu(x,y)
print('SKCM UV-proxy fraction median V600E/non',x.median(),y.median(),'MWU p',p,'n',len(x),len(y))
print('BRAF V600E alleles',sk.loc[sk.Chromosome.eq('chr7')&sk.Start_Position.astype(str).eq('140753336')&sk.Reference_Allele.eq('A')&sk.Tumor_Seq_Allele2.eq('T'),['Chromosome','Start_Position','Reference_Allele','Tumor_Seq_Allele2','HGVSc','HGVSp_Short','t_alt_count']].drop_duplicates().head().to_string(index=False))
