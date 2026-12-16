import gzip,csv,glob,os,json
import numpy as np,pandas as pd
from scipy.stats import fisher_exact
base='/app/analysis/raw/geo/GSE168243'
genes=['PTGS1','PTGS2','PTGER1','PTGER2','PTGER3','PTGER4','SCN10A','TRPV1','P2RX3','CALCA','TAC1','RBFOX3','SNAP25']
rows=[]
for f in sorted(glob.glob(base+'/*.csv.gz')):
    prep=os.path.basename(f).split('_')[1].split('.')[0]
    with gzip.open(f,'rt',newline='') as h:
        r=csv.reader(h)
        cells=next(r)[1:]
        n=len(cells)
        found={g:np.zeros(n,dtype=np.int64) for g in genes}
        total=np.zeros(n,dtype=np.int64); ngenes=np.zeros(n,dtype=np.int64)
        gene_seen=set()
        for line in r:
            if not line: continue
            g=line[0]
            vals=np.fromiter((int(x) if x else 0 for x in line[1:]),dtype=np.int64,count=n)
            total+=vals; ngenes+=(vals>0)
            if g in found:
                found[g]=vals; gene_seen.add(g)
    print(prep,n,'cells',len(gene_seen),'selected found',sorted(gene_seen),flush=True)
    for i,c in enumerate(cells):
        row={'prep':prep,'cell':c,'total_counts':int(total[i]),'detected_genes':int(ngenes[i])}
        for g in genes: row[g]=int(found[g][i])
        rows.append(row)
df=pd.DataFrame(rows)
# hDRG3 and hDRG5 are the same donor; retain a donor label for descriptive aggregation.
df['donor']=df['prep'].map({'prep1':'hDRG1','prep2':'hDRG2','prep3':'hDRG3','prep4':'hDRG4','prep5':'hDRG3','prep6':'hDRG6'})
df['nociceptor_marker_positive']=(df[['SCN10A','TRPV1','P2RX3','CALCA','TAC1']].sum(axis=1)>0)
df.to_csv('/app/analysis/out/gse168243_selected_gene_counts.csv.gz',index=False,compression='gzip')
summary=[]
for g in genes:
    for grp,sub in df.groupby('nociceptor_marker_positive'):
        summary.append({'gene':g,'group':'nociceptor_marker_positive' if grp else 'other_neuronal_nuclei','n_cells':len(sub),'n_detected':int((sub[g]>0).sum()),'detection_fraction':float((sub[g]>0).mean()),'mean_count':float(sub[g].mean()),'mean_cpm':float(1e6*sub[g].sum()/sub.total_counts.sum())})
summary=pd.DataFrame(summary)
summary.to_csv('/app/analysis/out/gse168243_selected_gene_summary.csv',index=False)
print('\nOVERALL')
print(summary.to_string(index=False,float_format=lambda x:f'{x:.5g}'))
# Donor-level detection fractions avoid treating nuclei as independent replicates.
donor=[]
for (d,grp),sub in df.groupby(['donor','nociceptor_marker_positive']):
    for g in genes:
        donor.append({'donor':d,'group':'nociceptor_marker_positive' if grp else 'other_neuronal_nuclei','gene':g,'n_cells':len(sub),'detection_fraction':float((sub[g]>0).mean())})
donor=pd.DataFrame(donor)
donor.to_csv('/app/analysis/out/gse168243_donor_detection.csv',index=False)
print('\nDONOR DETECTION RANGE')
for g in genes:
 for grp in ['nociceptor_marker_positive','other_neuronal_nuclei']:
  s=donor[(donor.gene==g)&(donor.group==grp)].detection_fraction
  print(g,grp,'donors',len(s),'median',s.median(),'min',s.min(),'max',s.max())
print('\nCELLS',len(df),'DONORS',df.donor.nunique(),'NOCICEPTOR-MARKER+',int(df.nociceptor_marker_positive.sum()))
