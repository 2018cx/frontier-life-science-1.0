from pathlib import Path
import hashlib
sources={
'data/GCST005527.tsv.gz':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005527/tsoi_2012_23143594_pso_efo0000676_1_ichip.sumstats.tsv.gz',
'data/GCST90019017_TYK2.tsv':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90019001-GCST90020000/GCST90019017/GCST90019017_buildGRCh37.tsv (byte-range extract)',
'data/deucravacitinib.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/SDF?record_type=3d',
'data/LB7_rcsb.json':'https://data.rcsb.org/rest/v1/core/chemcomp/LB7',
'data/6NZP.cif.gz':'https://files.rcsb.org/download/6NZP.cif.gz',
'data/6nzp_validation.xml.gz':'https://files.rcsb.org/pub/pdb/validation_reports/nz/6nzp/6nzp_validation.xml.gz',
'data/TYK2_P29597.json':'https://rest.uniprot.org/uniprotkb/P29597.json',
'data/P23458.json':'https://rest.uniprot.org/uniprotkb/P23458.json',
'data/O60674.json':'https://rest.uniprot.org/uniprotkb/O60674.json',
'data/P52333.json':'https://rest.uniprot.org/uniprotkb/P52333.json',
'data/mave_base1.csv':'https://api.mavedb.org/api/v1/score-sets/urn%3Amavedb%3A00001270-a-1/scores',
'data/mave_base100.csv':'https://api.mavedb.org/api/v1/score-sets/urn%3Amavedb%3A00001270-a-6/scores',
'data/mave_base100_rep.csv':'https://api.mavedb.org/api/v1/score-sets/urn%3Amavedb%3A00001270-a-9/scores',
'data/mave_abundance.csv':'https://api.mavedb.org/api/v1/score-sets/urn%3Amavedb%3A00001271-a-1/scores',
}
with open('inputs_manifest.tsv','w') as out:
 out.write('local_file\tbytes\tsha256\tsource\n')
 for p,u in sources.items():
  b=Path('/app/analysis/'+p).read_bytes();out.write(f'{p}\t{len(b)}\t{hashlib.sha256(b).hexdigest()}\t{u}\n')
