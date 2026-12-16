from pathlib import Path
import csv,xml.etree.ElementTree as X
P=Path('analysis/raw'); T=Path('analysis/tables')
wanted={'1169','1170','590291','1162306','1162307','12035','1803725','3946'}; seen=set()
with (T/'clinvar_structured_observations.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['variation','variation_name','SCV','submitter','affected_status','number_of_individuals','zygosity_fields','phenotype_identifiers']);
 for src in sorted(P.glob('vcv*.xml')):
  for r in X.parse(src).findall('VariationArchive'):
   i=r.get('VariationID');
   if i not in wanted or i in seen:continue
   seen.add(i); counts={};
   for a in r.findall('ClassifiedRecord/ClinicalAssertionList/ClinicalAssertion'):
    acc=a.find('ClinVarAccession'); org=acc.get('SubmitterName');
    for o in a.findall('ObservedInList/ObservedIn'):
     aff=o.findtext('Sample/AffectedStatus',''); n=o.findtext('Sample/NumberOfIndividuals',''); tags=[v.get('Type') for v in o.findall('ObservedData/Attribute') if v.get('Type') in {'Homozygote','CompoundHeterozygote','SingleHeterozygote'}]; ph=sorted({(t.get('DB'),t.get('ID')) for t in list(a.findall('TraitSet/Trait/XRef'))+list(o.findall('TraitSet/Trait/XRef'))});w.writerow([i,r.get('VariationName'),acc.get('Accession'),org,aff,n,tags,ph]);
     if aff=='yes':counts[org]=1
     if i=='12035':print('KLKB1 C548Y',acc.get('Accession'),aff,n,tags,ph)
   print('SCV organizations with structured affected=yes (not unique people, not necessarily exact disease):',i,r.get('VariationName'),len(counts))
