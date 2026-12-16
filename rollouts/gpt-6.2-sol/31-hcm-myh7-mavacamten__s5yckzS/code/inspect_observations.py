import gzip, xml.etree.ElementTree as E, collections
from pathlib import Path
D=Path('/app/data/raw');root=E.fromstring(gzip.open(D/'example_vcvs.xml.gz').read())
for v in root:
 print('\n', v.attrib['VariationName']);
 for c in v.findall('.//ClinicalAssertion'):
  traits=[x.text for x in c.findall('./TraitSet/Trait/Name/ElementValue')]
  if not any('hypertrophic' in (x or '').lower() for x in traits):continue
  print(c.find('./ClinVarAccession').get('Accession'),traits,c.findtext('./Classification/GermlineClassification'),[([ (y.tag,y.attrib,y.text.strip() if y.text else '') for y in o.findall('Sample/*') if y.tag!='Indication'],[(z.attrib,z.text.strip()[:120] if z.text else '') for z in o.findall('ObservedData/Attribute')]) for o in c.findall('./ObservedInList/ObservedIn')])
