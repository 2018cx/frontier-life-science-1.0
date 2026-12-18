from pathlib import Path
import gzip, json, re
import xml.etree.ElementTree as ET
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
root=Path('/app')
ref=Chem.RemoveHs(Chem.SDMolSupplier(str(root/'analysis/data/imatinib_cid5291.sdf'),removeHs=False)[0])
print('REFERENCE_CID',5291,'FORMULA',rdMolDescriptors.CalcMolFormula(ref),'HEAVY_ATOMS',ref.GetNumAtoms())
for pdb in ['1IEP','2HYY']:
    text=(root/f'analysis/data/{pdb}.pdb').read_text()
    print('ENTRY',pdb,'RESOLUTION',re.search(r'REMARK   2 RESOLUTION\.\s+([0-9.]+)',text).group(1),'SPECIES',re.search(r'SOURCE   2 ORGANISM_SCIENTIFIC: (.*?);',text).group(1))
    # Byte counts are limited to the STI heteroatoms in the coordinate chain.
    rows=[x for x in text.splitlines() if x.startswith('HETATM') and x[17:20].strip()=='STI' and x[21]=='A']
    elements=[r[76:78].strip() for r in rows]
    print('LIGAND',pdb,'HEAVY_ATOMS',len(rows),'CNO_COMPOSITION',{e:elements.count(e) for e in ['C','N','O']})
for pdb,n in [('1IEP',7),('2HYY',8)]:
    tree=ET.parse(gzip.open(root/f'analysis/data/raw_{n}.validation.xml.gz','rt'))
    print('DENSITIES',pdb,[el.attrib for el in tree.getroot().iter() if el.attrib.get('resname')=='STI'])
# Exact junction loci from guide map do not exclude all possible guides; only no start exactly on caller breakpoint.
g=pd.read_csv(root/'analysis/data/DepMap23Q2_AvanaGuideMap.csv')
for chromosome,position in [(22,23290413),(22,23289621),(9,130854064)]:
    q=g[g.GenomeAlignment.eq(f'chr{chromosome}_{position}_+') | g.GenomeAlignment.eq(f'chr{chromosome}_{position}_-')]
    print('EXACT_BREAKPOINT_GUIDE_LOCI',chromosome,position,len(q))
