from fetch import *
import json
id=json.load(open(raw/'XDH.json'))['canonical_transcript'].split('.')[0];print(id)
d={'cds.fa':f'https://grch37.rest.ensembl.org/sequence/id/{id}?type=cds;content-type=text/x-fasta','exons.json':f'https://grch37.rest.ensembl.org/map/cds/{id}/1..3990?content-type=application/json','flav.xlsx':'https://zenodo.org/records/19515840/files/Dataset_S1.xlsx?download=1','pep.json':'https://zenodo.org/api/records/19378973','ref3bdj.cif.gz':'https://files.rcsb.org/download/3BDJ-sf.cif.gz','ref8j79.cif.gz':'https://files.rcsb.org/download/8J79-sf.cif.gz'}
fetch(d)
