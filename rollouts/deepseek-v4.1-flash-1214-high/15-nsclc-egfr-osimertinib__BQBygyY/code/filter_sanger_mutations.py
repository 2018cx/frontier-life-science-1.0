import zipfile,csv
src='/app/analysis/raw/sanger/mutations_all_20260724.zip';out='/app/analysis/raw/sanger/selected_mutations_all.csv'
keep={'EGFR','KRAS','ERBB2','BRAF'}
with zipfile.ZipFile(src) as z,z.open(z.namelist()[0]) as f,open(out,'w',newline='') as o:
 r=csv.reader((x.decode() for x in f));w=csv.writer(o);h=next(r);w.writerow(h);gi=h.index('gene_symbol');n=0
 for row in r:
  if row and row[gi] in keep:w.writerow(row);n+=1
print('retained',n)
