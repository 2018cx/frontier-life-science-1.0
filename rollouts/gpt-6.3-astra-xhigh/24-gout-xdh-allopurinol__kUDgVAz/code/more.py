from fetch import fetch
import requests,re
files={n+'.json':'https://clinicaltrials.gov/api/v2/studies/'+n for n in 'NCT04772313 NCT00175019 NCT02956278 NCT03994731 NCT01510769 NCT02187029 NCT04513366 NCT04596540'.split()}
files.update({n+'.cif':'https://files.rcsb.org/download/'+n+'.cif' for n in '3AMZ 2CKJ 7D6O 1N5X'.split()})
files.update({n+'.xml.gz':f'https://files.rcsb.org/pub/pdb/validation_reports/{n[1:3]}/{n}/{n}_validation.xml.gz' for n in ['3bdj','8j79','3eub','3amz']})
files.update({n+'.json':f'https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/{n}?content-type=application/json' for n in ['XDH','SLC2A9','ABCG2','SLC22A12','GCKR','SLC17A1','SLC22A11','SLC16A9','PDZK1']})
fetch(files)
