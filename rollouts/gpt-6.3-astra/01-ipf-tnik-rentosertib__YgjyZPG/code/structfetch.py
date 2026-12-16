from fetch import *
import json
ids=sorted(set(x['pdb_id'] for x in json.load(open('pdb'))['Q9UKE5']))
print(ids)
batch({i+'.cif':'https://www.ebi.ac.uk/pdbe/entry-files/download/'+i+'.cif' for i in ids})
