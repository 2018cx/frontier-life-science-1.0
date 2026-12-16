from fetch import run
import json
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152075/'
run({**{p+'.pdb':'https://files.rcsb.org/download/'+p+'.pdb' for p in {x['pdb_id'].upper() for x in json.load(open('pdbe.json'))['Q2M2I8'] if x['coverage']>.2}},'nose.gz':base+'suppl/GSE152075_raw_counts_GEO.txt.gz','meta.gz':base+'matrix/GSE152075_series_matrix.txt.gz','identity.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/baricitinib/cids/JSON'})
