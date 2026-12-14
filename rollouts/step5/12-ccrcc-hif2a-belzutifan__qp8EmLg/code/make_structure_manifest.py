from pathlib import Path
import hashlib,csv
root=Path('/app/analysis/structures')
items=[
('7W80 mmCIF','https://files.rcsb.org/download/7W80.cif','7W80.cif.cif'),
('7W80 entry','https://data.rcsb.org/rest/v1/core/entry/7W80','7W80.entry.json'),
('7W80 ARNT entity','https://data.rcsb.org/rest/v1/core/polymer_entity/7W80/1','7W80.polymer.json'),
('7W80 EPAS1 entity','https://data.rcsb.org/rest/v1/core/polymer_entity/7W80/2','7W80.polymer2.json'),
('7W80 ligand entity','https://data.rcsb.org/rest/v1/core/nonpolymer_entity/7W80/3','7W80.nonpolymer3.json'),
('72Q chemical component','https://data.rcsb.org/rest/v1/core/chemcomp/72Q','72Q.json'),
('5TBM mmCIF','https://files.rcsb.org/download/5TBM.cif','5TBM.cif.cif'),
('5TBM entry','https://data.rcsb.org/rest/v1/core/entry/5TBM','5TBM.entry.json'),
('5TBM EPAS1 entity','https://data.rcsb.org/rest/v1/core/polymer_entity/5TBM/1','5TBM.polymer.json'),
('5TBM ARNT entity','https://data.rcsb.org/rest/v1/core/polymer_entity/5TBM/2','5TBM.polymer2.json'),
('5TBM ligand entity','https://data.rcsb.org/rest/v1/core/nonpolymer_entity/5TBM/3','5TBM.nonpolymer3.json'),
('79A chemical component','https://data.rcsb.org/rest/v1/core/chemcomp/79A','79A.json'),
('UniProt human EPAS1','https://rest.uniprot.org/uniprotkb/Q99814.json','UniProt_Q99814.json'),
('UniProt mouse EPAS1','https://rest.uniprot.org/uniprotkb/P97481.json','UniProt_P97481.json'),
]
with (root/'manifest.tsv').open('w',newline='') as h:
    w=csv.writer(h,delimiter='\t'); w.writerow(['record','url','local_file','bytes','sha256'])
    for name,url,local in items:
        p=root/local
        w.writerow([name,url,local,p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest()])
print(root/'manifest.tsv')
