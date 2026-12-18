import gzip,csv
with gzip.open('analysis/data/GSE32537_series_matrix.txt.gz','rt') as f:
 reader=csv.reader(f,delimiter='\t')
 print('TEST csv', next(reader))
print('DONE')
