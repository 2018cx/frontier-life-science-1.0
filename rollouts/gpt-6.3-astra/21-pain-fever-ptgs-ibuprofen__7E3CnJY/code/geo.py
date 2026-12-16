from fetch import *
import gzip,re
ids=['GSE281503','GSE253438','GSE267799','GSE38072','GSE255686']
def base(i):return 'https://ftp.ncbi.nlm.nih.gov/geo/series/'+i[:-3]+'nnn/'+i+'/'
files={i+'.gz':base(i)+'matrix/'+i+'_series_matrix.txt.gz' for i in ids}
files.update({i:base(i)+'suppl/' for i in ids})
