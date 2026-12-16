import sys;sys.path.insert(0,'/app/analysis');import net,requests,time
# NCBI PMC OA / BioProject / SRA / GEO via eutils
for db,q in [
 ('pmc','"beclomethasone" AND "NOS2"'),('pmc','"beclomethasone" AND "nitric oxide synthase"'),('pmc','"beclomethasone" AND "iNOS"'),
 ('sra','"beclomethasone" AND "Homo sapiens"[Organism]'),('sra','"NOS2" AND "beclomethasone"'),
 ('gds','"NOS2" AND "beclomethasone"'),('gds','"NOS2" AND ("corticosteroid" OR "glucocorticoid") AND "Homo sapiens"[Organism]'),
 ('gds','"NOS2" AND "asthma" AND "Homo sapiens"[Organism]')]:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':db,'term':q,'retmax':100,'retmode':'json'},timeout=60)
 print(db,q,r.status_code,r.text[:500])
