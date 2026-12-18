import csv
src='/app/analysis/raw/depmap25q2_processed_crispr.csv';out='/app/analysis/raw/depmap25q2_egfr_subset.csv'
genes=['EGFR','ERBB2','KRAS','BRAF','PIK3CA','MTOR','RB1','TP53','RPL3','RPL5']
with open(src,newline='') as f,open(out,'w',newline='') as o:
 r=csv.reader(f);h=next(r);w=csv.writer(o);meta=h[:6];ix=[h.index(g) for g in genes];w.writerow(meta+genes);n=0
 for row in r:
  if len(row)>max(ix):w.writerow(row[:6]+[row[i] for i in ix]);n+=1
print('wrote',n)
