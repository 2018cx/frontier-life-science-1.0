import requests, concurrent.futures, pathlib,sys,time
p=pathlib.Path('/app/data/raw'); p.mkdir(exist_ok=True,parents=True)
jobs={
 '6f7b.cif':'https://files.rcsb.org/download/6F7B.cif','6f7b-sf.cif':'https://files.rcsb.org/download/6F7B-sf.cif','4r8q.cif':'https://files.rcsb.org/download/4R8Q.cif','4qpm.cif':'https://files.rcsb.org/download/4QPM.cif',
 'CVQ.cif':'https://files.rcsb.org/ligands/download/CVQ.cif','bay.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/118958833/SDF',
 '6f7b_validation.xml.gz':'https://files.rcsb.org/pub/pdb/validation_reports/f7/6f7b/6f7b_validation.xml.gz',
 'GSE292620.txt':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292620&targ=all&form=text&view=quick',
 'GSE292620_ftp.html':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE292nnn/GSE292620/suppl/',
 'sra_runinfo.csv':'https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE292620',
 'dep_release_readme.txt':'https://ndownloader.figshare.com/files/51065795','Model.csv':'https://ndownloader.figshare.com/files/51065297','CRISPRScreenMap.csv':'https://ndownloader.figshare.com/files/51065159','ScreenSequenceMap.csv':'https://ndownloader.figshare.com/files/51065828','OmicsSignatures.csv':'https://ndownloader.figshare.com/files/51065726','OmicsDefaultModelProfiles.csv':'https://ndownloader.figshare.com/files/51065339','AchillesCommonEssentialControls.csv':'https://ndownloader.figshare.com/files/51063560','AchillesNonessentialControls.csv':'https://ndownloader.figshare.com/files/51063566','CRISPRGeneEffect.csv':'https://ndownloader.figshare.com/files/51064667','OmicsAbsoluteCNSegmentsProfile.csv':'https://ndownloader.figshare.com/files/51065321'}
jobs.update({
    'AvanaGuideMap.csv': 'https://ndownloader.figshare.com/files/51063575',
    'CRISPRInferredModelGrowthRate.csv': 'https://ndownloader.figshare.com/files/51065027',
    'cytoBand.txt.gz': 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz',
    'gencode_attrs.tsv.gz': 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeAttrsV39.txt.gz',
    'goa_human.gaf.gz': 'https://current.geneontology.org/annotations/goa_human.gaf.gz',
    'go-basic.obo': 'https://current.geneontology.org/ontology/go-basic.obo',
    'PDBe_map.ccp4': 'https://www.ebi.ac.uk/pdbe/coordinates/files/6f7b.ccp4',
    'ADP_compare.ccp4': 'https://www.ebi.ac.uk/pdbe/coordinates/files/6f7b_diff.ccp4',
})
for cell in ['H2052', 'H2452', 'H28']:
    jobs[f'{cell}_counts.txt.gz'] = f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE292nnn/GSE292620/suppl/GSE292620_{cell}_counts.txt.gz'

def fetch(item):
 name,url=item
 if (p/name).exists():return
 for i in range(3):
  try:
   with requests.get(url,stream=True,timeout=(20,60)) as r:
    r.raise_for_status(); assert r.status_code == 200
    with (p/(name+'.tmp')).open('wb') as f:
     for chunk in r.iter_content(2**20):f.write(chunk)
   (p/(name+'.tmp')).replace(p/name); print(name,(p/name).stat().st_size,flush=True); return
  except Exception as e: print(name,e,flush=True);time.sleep(1)
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:list(pool.map(fetch,((k,v) for k,v in jobs.items() if not sys.argv[1:] or k in sys.argv[1:])))
