from fetch import *
a=dict(x.split() for x in open('urls'))
d={k:a[k] for k in 'pdb rent.sdf 32537.gz 570.annot.gz 17586.annot.gz 14550.annot.gz 15207.annot.gz 53845.gz 110147.gz 150910.suppl 124685.gz 6480.annot.gz'.split() if k in a}
for i in [17586,14550,6480,15207,570]:d[f'{i}.txt']=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL{i}&targ=self&form=text&view=full'
d['tn.fa']='https://rest.uniprot.org/uniprotkb/Q9UKE5.fasta'
batch(d)
