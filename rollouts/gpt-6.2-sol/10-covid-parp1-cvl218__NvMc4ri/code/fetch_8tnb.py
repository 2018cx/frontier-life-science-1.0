from fetch import f
from concurrent.futures import ThreadPoolExecutor
j={'8TNB.cif':'https://files.rcsb.org/download/8TNB.cif','8TNB-sf.cif':'https://files.rcsb.org/download/8TNB-sf.cif','8tnb_validation.xml.gz':'https://files.rcsb.org/pub/pdb/validation_reports/tn/8tnb/8tnb_validation.xml.gz','8tnb_2fofc.dsn6':'https://edmaps.rcsb.org/maps/8tnb_2fofc.dsn6','8tnb_fofc.dsn6':'https://edmaps.rcsb.org/maps/8tnb_fofc.dsn6'}
with ThreadPoolExecutor() as e:list(e.map(f,j.items()))
