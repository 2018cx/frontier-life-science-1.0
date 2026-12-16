from pathlib import Path
from collections import Counter
from xml.etree import ElementTree as ET
from Bio import SeqIO
from Bio.Seq import Seq
p=Path('data')
records={r.get('VariationID'):r for f in p.glob('clin_*.xml') for r in ET.parse(f).getroot()}
cds={}
for k in ['r','l']:
 r=SeqIO.read(p/f'pk_{k}.gb','genbank'); f=next(x for x in r.features if x.type=='CDS'); cds[k]=f.extract(r.seq); print(k,r.id,f.qualifiers['protein_id'],len(cds[k].translate(to_stop=True)))
ref=str(SeqIO.read(p/'protein','fasta').seq);print('PK-R equals P30613',str(cds['r'].translate(to_stop=True))==ref)

def case(vid):
 r=records[vid]; v=r.find('./ClassifiedRecord/SimpleAllele'); print(vid,r.get('VariationName'),sorted({x.get('Type') for x in v.findall('./HGVSlist/HGVS/MolecularConsequence')}) if v is not None else None)
 for a in r.findall('.//ClinicalAssertion'):
  acc=a.find('ClinVarAccession').get('Accession')
  if acc in {'SCV005043277','SCV005043794','SCV007539361','SCV005382399'}:
   print(acc,'sample:', ' '.join(t.strip() for t in a.find('.//ObservedIn').itertext() if t.strip()))
   print('disease identifiers:',[x.attrib for x in a.findall('./TraitSet/Trait/XRef')])
for vid in ('3235888','440152','2434888','3367076','1511','1513','1510'):case(vid)
for n,base in [(1529,'A'),(1456,'T'),(1436,'A'),(1129,'G'),(1463,'A')]:
 i=n-1;k=i//3*3; regular=cds['r'][k:k+3]; changed=Seq(str(regular)[:i%3]+base+str(regular)[i%3+1:]); print(n,regular,changed,f'{regular.translate()}{k//3+1}{changed.translate()}')
for vid in ('1511','1513','1510'):
 r=records[vid]; print('freq',vid,[(x.get('Source'),x.get('Value')) for x in r.findall('./ClassifiedRecord/SimpleAllele/AlleleFrequencyList/AlleleFrequency') if 'gnomAD' in x.get('Source','')])
print('parent activities / lower reference',*[round(x/8,3) for x in [5.98,6.22]])
cons=Counter()
for r in records.values():
 v=r.find('./ClassifiedRecord/SimpleAllele')
 if v is not None:
  terms={x.get('Type') for x in v.findall('./HGVSlist/HGVS/MolecularConsequence')}
  cons.update(terms)
print('variant records',len(records),'consequence counts, any transcript, not exclusive',cons)
