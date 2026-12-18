import zipfile,csv
p='/app/analysis/raw/sanger/GDSC2_public_raw_data.zip';out='/app/analysis/raw/sanger/gdsc2_osimertinib_raw.csv'
with zipfile.ZipFile(p) as z,z.open([x for x in z.namelist() if x.endswith('.csv')][0]) as f,open(out,'w',newline='') as o:
 r=csv.reader((x.decode() for x in f));h=next(r);di=h.index('DRUG_ID');w=csv.writer(o);w.writerow(h);n=0
 for row in r:
  if row[di]=='1919':w.writerow(row);n+=1
print('rows',n)
