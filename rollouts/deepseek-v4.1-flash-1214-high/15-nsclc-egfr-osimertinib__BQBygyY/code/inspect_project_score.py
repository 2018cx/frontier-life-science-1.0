import zipfile,csv
p='/app/analysis/raw/sanger/Project_Score2_fitness_scores.zip';n=[x for x in zipfile.ZipFile(p).namelist() if 'scaled' in x][0]
with zipfile.ZipFile(p) as z,z.open(n) as f:rows=list(csv.reader((x.decode() for x in f),delimiter='\t'))
names=rows[0][3:];ids=rows[1][3:]
for gene in ['EGFR','KRAS','RPL3','RPL5']:
 x=next(row for row in rows[5:] if row[1]==gene)
 print(gene,[(n,i,v) for n,i,v in zip(names,ids,x[3:]) if n.replace('-','') in ['HCC827','HCC4006','H3255','NCIH1650','PC14','A549','NCIH1975']])
