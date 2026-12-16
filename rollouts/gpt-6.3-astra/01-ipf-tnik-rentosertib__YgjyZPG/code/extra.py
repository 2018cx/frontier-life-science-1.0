from fetch import *
u='https://www.ebi.ac.uk/pdbe/entry-files/download/'
g='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135893/suppl/GSE135893_'
batch({'sf.cif':u+'r8zmlsf.ent','validation.xml':u+'8zml_validation.xml','map.ccp4':u+'8zml.ccp4','diff.ccp4':u+'8zml_diff.ccp4','barcodes.gz':g+'barcodes.tsv.gz','15207.txt':dict(x.split() for x in open('urls'))['15207.txt']})
