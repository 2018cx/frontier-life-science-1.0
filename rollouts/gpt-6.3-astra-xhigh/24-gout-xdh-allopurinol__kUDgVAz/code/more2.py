from fetch import *
import json,zipfile
files={f'dect{i}.zip':requests.get('https://api.figshare.com/v2/articles/'+str(i)).json()['files'][0]['download_url'] for i in [14775748,14775751]}
files['allcds.json']='https://grch37.rest.ensembl.org/map/cds/ENST00000379416/1..4002?content-type=application/json'
files.update({n+'.json':'https://clinicaltrials.gov/api/v2/studies/'+n for n in 'NCT00325195 NCT01309450 NCT00325169 NCT01043404 NCT00171658'.split()})
files.update({n+'.sdf':'https://files.rcsb.org/ligands/download/'+n+'_ideal.sdf' for n in ['141','XAN','URC','HPA','TEI']});files['febuxostat.sdf']='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/febuxostat/SDF'
fetch(files)
for p in raw.glob('*.zip'):print(p,zipfile.ZipFile(p).namelist()[:10])
