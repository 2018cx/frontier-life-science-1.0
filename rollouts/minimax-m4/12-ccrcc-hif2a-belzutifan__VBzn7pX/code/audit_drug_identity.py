#!/usr/bin/env python3
import json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
p=json.load(open('/app/analysis/pubchem/belzutifan_properties.json'))['PropertyTable']['Properties'][0]
syn=json.load(open('/app/analysis/pubchem/belzutifan_synonyms.json'))['InformationList']['Information'][0]
D=MMCIF2Dict('/app/analysis/rcsb/72Q.cif')
desc=dict(zip(D['_pdbx_chem_comp_descriptor.type'],D['_pdbx_chem_comp_descriptor.descriptor']))
print('PubChem CID',p['CID'],'Title',p['Title'],'InChIKey',p['InChIKey'])
print('PT2977 in PubChem synonyms:', 'PT2977' in syn['Synonym'])
print('MK-6482 in PubChem synonyms:', 'MK-6482' in syn['Synonym'])
print('72Q in PubChem synonyms:', '72Q' in syn['Synonym'])
print('PDB component 72Q synonym:',D['_chem_comp.pdbx_synonyms'])
print('PDB component 72Q InChIKey:',desc['InChIKey'])
print('InChIKey exact match:',p['InChIKey']==desc['InChIKey'])
