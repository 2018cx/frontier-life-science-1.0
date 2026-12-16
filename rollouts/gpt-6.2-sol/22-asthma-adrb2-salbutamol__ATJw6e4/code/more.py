exec(open('analysis/acquire.py').read().split('get=')[0])
root='https://pubchem.ncbi.nlm.nih.gov'
ftp='https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay'
get={}
for a in [1963593,1963592,1760528,1760529,426234,426239,426240,1137784,1137783,1798580,485366,1961698,1906919,1906920]:
 d=f'{a//1000*1000:07d}_{a//1000*1000+999:07d}'
 get[f'{a}.csv.gz']=f'{ftp}/CSV/Data/{d}/{a}.csv.gz'
 get[f'{a}.xml.gz']=f'{ftp}/XML/{d}/{a}.xml.gz'
for n,u in {'pug1':'/rest/pug/assay/aid/1963593/concise/CSV','pug2':'/rest/pug/assay/aid/1963593/CSV?cid=2083','pug3':'/rest/pug_view/data/assay/1963593/JSON','pug4':'/bioassay/1963593','sdf2':'/rest/pug/compound/CID/2083/record/SDF?record_type=2d','sdf3':'/rest/pug/compound/cid/2083/property/MolecularFormula,InChI,InChIKey,SMILES/JSON','sdf4':'/rest/pug/compound/cid/2083/property/MolecularFormula,InChIKey/JSON'}.items(): get[n]=root+u
for a in ['GSE38003','GSE52778','GSE40996']:
 pre=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}'
 get[a+'_suppl']=pre+'/suppl/'
 get[a+'_matrix.gz']=pre+f'/matrix/{a}_series_matrix.txt.gz'
for a in ['NCT06644924','NCT01899144','NCT02126839','NCT00583778','NCT01210170','NCT00708227','NCT06433921','NCT04912596']:
 get[a+'.json']=f'https://clinicaltrials.gov/api/v2/studies/{a}'
for a in ['6H7M','2Y04']:
 get[a+'.cif']=f'https://files.rcsb.org/download/{a}.cif'
exec(open('analysis/acquire.py').read().split('def f(x):')[1].join(['def f(x):','']))
