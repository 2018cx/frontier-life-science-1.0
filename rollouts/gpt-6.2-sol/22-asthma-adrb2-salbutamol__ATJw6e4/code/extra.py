exec(open('analysis/acquire.py').read().split('get=')[0])
root='https://pubchem.ncbi.nlm.nih.gov'; ftp='https://ftp.ncbi.nlm.nih.gov'; get={}
for a,s in [(1963593,144207998),(1760528,103195118),(1760529,103195118),(426240,103195118),(426239,103195118),(426234,103195118),(426144,103195118),(426237,103195118),(426238,103195118),(1137784,103195118),(1798580,440739082)]:
 get[f'v{a}']=f'{root}/rest/pug_view/data/assay/{a}/JSON'
 get[f'summary{a}']=f'{root}/rest/pug/assay/aid/{a}/concise/CSV'
 for k,v in {'sidcsv':f'/CSV?sid={s}','sidjson':f'/JSON?sid={s}','allcsv':'/CSV','alljson':'/JSON'}.items():
  if a in [1963593,1760529,426240]: get[f'{k}{a}']=f'{root}/rest/pug/assay/aid/{a}{v}'
get['GSE38003.tar']=f'{ftp}/geo/series/GSE38nnn/GSE38003/suppl/GSE38003_RAW.tar'
get['GSE52778_expression.gz']=f'{ftp}/geo/series/GSE52nnn/GSE52778/suppl/GSE52778_All_Sample_FPKM_Matrix.txt.gz'
get['68H.cif']='https://files.rcsb.org/ligands/download/68H.cif'
get['emd-30681.xml']='https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-30681/header/emd-30681.xml'
get['emd-30681.map.gz']='https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-30681/map/emd_30681.map.gz'
exec('def f(x):'+open('analysis/acquire.py').read().split('def f(x):')[1])
