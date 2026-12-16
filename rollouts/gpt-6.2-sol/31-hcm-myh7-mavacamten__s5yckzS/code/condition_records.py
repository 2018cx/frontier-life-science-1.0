import gzip, xml.etree.ElementTree as E, collections
from pathlib import Path
D=Path('/app/data/raw');root=E.fromstring(gzip.open(D/'example_vcvs.xml.gz').read())
for v in root:
 print(v.attrib['VariationName'],v.get('Accession'),v.get('Version'));
 for r in v.findall('.//RCVAccession'):
  traits=[' '.join(x.itertext()).strip() for x in r.findall('./ClassifiedConditionList/ClassifiedCondition')];
  if any('hypertroph' in s.lower() or 'dilated' in s.lower() for s in traits):print('RCV',r.attrib,traits)
 out=collections.Counter()
 for c in v.findall('.//ClinicalAssertion'):
  tr=c.find('./TraitSet'); acc=c.find('./ClinVarAccession');
  if tr is None or acc is None: continue
  codes={x.get('ID') for x in tr.iter('XRef')};names={x.text.lower() for x in tr.findall('./Trait/Name/ElementValue') if x.text};
  is_hcm=bool(codes&{'C0007194','C3495498','192600','0005045','0008647','HP:0001639','217569','PS192600'} or any('hypertroph' in s for s in names));
  classification=c.findtext('./Classification/GermlineClassification');
  if not is_hcm: continue
  accno=acc.get('Accession'); out[classification]+=1
  for obs in c.findall('./ObservedInList/ObservedIn'):
   sample=obs.find('Sample');
   if sample is None:continue
   org=sample.findtext('Origin'); aff=sample.findtext('AffectedStatus'); fam=[x.attrib for x in sample.findall('FamilyData')];
   counts=[(x.attrib.get('Type'),x.attrib['integerValue']) for x in obs.findall('ObservedData/Attribute') if 'integerValue' in x.attrib];
   if fam or counts or aff=='yes': print(' structured',accno,acc.get('OrgID'),sorted(names),aff,org,fam,counts)
 print(' HCM assertions',out)
