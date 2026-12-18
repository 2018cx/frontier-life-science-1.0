import zipfile,csv,pandas as pd
ids=set(pd.read_csv('/app/analysis/raw/sanger/gdsc2_osimertinib_raw.csv',usecols=['BARCODE']).BARCODE.astype(str))
p='/app/analysis/raw/sanger/GDSC2_public_raw_data.zip';out='/app/analysis/raw/sanger/gdsc2_osimertinib_screens.csv'
with zipfile.ZipFile(p) as z,z.open([x for x in z.namelist() if x.endswith('.csv')][0]) as f,open(out,'w',newline='') as o:
 r=csv.reader((x.decode() for x in f));h=next(r);bi=h.index('BARCODE');w=csv.writer(o);w.writerow(h);n=0
 for row in r:
  if row[bi] in ids:w.writerow(row);n+=1
print('rows',n)
