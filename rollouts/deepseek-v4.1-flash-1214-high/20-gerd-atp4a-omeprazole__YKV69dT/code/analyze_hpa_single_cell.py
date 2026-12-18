import zipfile,csv
genes={'ATP4A','ATP4B','HRH2','CCKBR','CHRM3'}
cells={'parietal cells','gastric chief cells','mucous neck cells','foveolar cells','esophageal apical cells','esophageal basal cells'}
z=zipfile.ZipFile('/app/analysis/HPA_rna_single_cell_type.tsv.zip')
with z.open(z.namelist()[0]) as raw:
 r=csv.DictReader((x.decode().rstrip('\n') for x in raw),delimiter='\t')
 rows=[x for x in r if x['Gene name'] in genes and x['Cell type'] in cells]
with open('/app/analysis/HPA_selected_celltypes.tsv','w') as o:
 w=csv.DictWriter(o,fieldnames=['Gene name','Gene','Cell type','nCPM'],delimiter='\t'); w.writeheader(); w.writerows(rows)
for g in sorted(genes):
 print('\n'+g)
 for x in rows:
  if x['Gene name']==g: print(x['Cell type'],x['nCPM'])
