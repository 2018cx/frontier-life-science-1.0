import hashlib,json,os
items=[
('/app/analysis/data/GCST90984669.h.tsv.gz','https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90984001-GCST90985000/GCST90984669/harmonised/GCST90984669.h.tsv.gz'),
('/app/analysis/data/GCST90984669.h.tsv.gz.tbi','https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90984001-GCST90985000/GCST90984669/harmonised/GCST90984669.h.tsv.gz.tbi'),
('/app/analysis/data/GCST005527.tsv.gz','https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005527/tsoi_2012_23143594_pso_efo0000676_1_ichip.sumstats.tsv.gz'),
('/app/analysis/data/GCST90081841_buildGRCh38.tsv.gz','https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90081001-GCST90082000/GCST90081841/GCST90081841_buildGRCh38.tsv.gz'),
('/app/analysis/data/GCST90081842_buildGRCh38.tsv.gz','https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90081001-GCST90082000/GCST90081842/GCST90081842_buildGRCh38.tsv.gz'),
('/app/analysis/data/GCST90077855_buildGRCh38.tsv.gz','https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90077001-GCST90078000/GCST90077855/GCST90077855_buildGRCh38.tsv.gz'),
('/app/analysis/data/00001271-a-1_scores.csv','https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00001271-a-1/scores?start=0&limit=100000'),
('/app/analysis/data/00001270-a-6_scores.csv','https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00001270-a-6/scores?start=0&limit=100000'),
('/app/analysis/data/6NZP.cif','https://files.rcsb.org/download/6NZP.cif'),
('/app/analysis/data/6NZP-sf.cif','https://files.rcsb.org/download/6NZP-sf.cif'),
('/app/analysis/raw/6nzp_full_validation.pdf','https://files.rcsb.org/validation/view/6nzp_full_validation.pdf'),
('/app/analysis/data/LB7_ideal.sdf','https://files.rcsb.org/ligands/download/LB7_ideal.sdf'),
('/app/analysis/data/deucravacitinib_pubchem_2d.sdf','https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/SDF?record_type=2d'),
('/app/analysis/raw/pubchem_aid_1645849_full.json','https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1645849/JSON'),
('/app/analysis/raw/pubchem_aid_1645850_full.json','https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1645850/JSON'),
('/app/analysis/raw/pubchem_aid_2284501_full.json','https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/2284501/JSON'),
('/app/analysis/raw/patent_KR20150081339A.pdf','https://patentimages.storage.googleapis.com/68/ca/13/5493ab21557289/KR20150081339A.pdf'),
('/app/analysis/raw/clinicaltrials_NCT03624127.json','https://clinicaltrials.gov/api/v2/studies/NCT03624127'),
('/app/analysis/raw/clinicaltrials_NCT03611751.json','https://clinicaltrials.gov/api/v2/studies/NCT03611751'),
('/app/analysis/data/4L00.pdb','https://files.rcsb.org/download/4L00.pdb'),
('/app/analysis/data/4FVP.pdb','https://files.rcsb.org/download/4FVP.pdb'),
('/app/analysis/data/AF_P52333.pdb','https://alphafold.ebi.ac.uk/files/AF-P52333-F1-model_v6.pdb'),
]
out=[]
for p,u in items:
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 out.append({'path':p,'bytes':os.path.getsize(p),'sha256':h.hexdigest(),'source':u})
json.dump(out,open('/app/analysis/results/evidence_manifest.json','w'),indent=1)
for x in out:print(x['bytes'],x['sha256'][:16],x['path'])
