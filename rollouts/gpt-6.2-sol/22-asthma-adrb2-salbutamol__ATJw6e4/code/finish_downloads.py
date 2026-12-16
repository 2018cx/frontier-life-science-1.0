exec(open('analysis/acquire.py').read().split('get=')[0])
root='https://pubchem.ncbi.nlm.nih.gov'; get={}
for a in [1760528,426144,426234,426237,426238,426239,1137784,1137785,1137786,481519,481517,1906919,1906920,395059]:
 get[f'sidcsv{a}']=f'{root}/rest/pug/assay/aid/{a}/CSV?sid=103195118'
for a in [1906919,1906920,395059,481519,481517]:
 get[f'v{a}']=f'{root}/rest/pug_view/data/assay/{a}/JSON'
for c in [2083,3779,6167,4904,9827892]:
 get[f'cid{c}']=f'{root}/rest/pug/compound/cid/{c}/property/Title,InChIKey/JSON'
get['sidcsv1963593_both']=f'{root}/rest/pug/assay/aid/1963593/CSV?sid=144207998,170465034'
exec('def f(x):'+open('analysis/acquire.py').read().split('def f(x):')[1])
