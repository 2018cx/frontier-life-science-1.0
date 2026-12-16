from fetch import *
import json
fs=json.load(open('fig'))['files'];print(fs[0],flush=True)
batch(dict(cvq='https://files.rcsb.org/ligands/download/CVQ.cif',sf='https://files.rcsb.org/download/6f7b-sf.cif',val='https://files.rcsb.org/pub/pdb/validation_reports/f7/6f7b/6f7b_validation.xml.gz',**{f['name']:f['download_url'] for f in fs if f['name'] in ['Model.csv','CRISPRGeneEffect.csv','OmicsAbsoluteCNSegmentsProfile.csv','AvanaGuideMap.csv','ScreenSequenceMap.csv','CRISPRScreenMap.csv','AvanaLogfoldChange.csv']}))
