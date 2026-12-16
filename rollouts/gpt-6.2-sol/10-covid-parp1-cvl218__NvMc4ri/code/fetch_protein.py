from fetch import f
from concurrent.futures import ThreadPoolExecutor
base='https://ftp.ebi.ac.uk/pride/data/archive/2021/07/PXD021152/'
j=[('PXD021152_proteinGroups.txt',base+'proteinGroups.txt'),('PXD021152_labels.csv',base+'SARS2_ACE2-A549_TMT_Labelling_Strategy.csv'),('PXD021152_sdrf.tsv',base+'PXD021152_community_annotated.sdrf.tsv')]
with ThreadPoolExecutor() as e:list(e.map(f,j))
