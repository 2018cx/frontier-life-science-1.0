import glob,xml.etree.ElementTree as ET,re,json,collections,pandas as pd
files=sorted(glob.glob('/app/analysis/clinvar_*.xml'))
items={}
for f in files:
 root=ET.parse(f).getroot()
 for v in root.findall('VariationArchive'):
  if v.find('.//GeneList/Gene[@Symbol="TTR"]') is None: continue
  vid=v.attrib['VariationID']
  simple=v.find('./ClassifiedRecord/SimpleAllele')
  loc=simple.find('./Location/SequenceLocation[@Assembly="GRCh38"]') if simple is not None else None
  agg=v.find('./ClassifiedRecord/Classifications/GermlineClassification')
  cls=agg.findtext('Description') if agg is not None else ''
  review=agg.findtext('ReviewStatus') if agg is not None else ''
  # union all current RCV trait names and evidence-like fields
  traits=[]
  for ts in v.findall('.//ClassifiedRecord/Classifications/GermlineClassification/ConditionList/TraitSet'):
   for ev in ts.findall('.//ElementValue'):
    if ev.text: traits.append(ev.text.strip())
  pc=simple.findtext('./ProteinChange') if simple is not None else ''
  cdna=[]
  for h in simple.findall('./HGVSlist/HGVS[@Type="coding"]') if simple is not None else []:
   ne=h.find('NucleotideExpression'); pe=h.find('ProteinExpression')
   if ne is not None and ne.attrib.get('MANESelect')=='true' or (ne is not None and ne.attrib.get('sequenceAccessionVersion','').startswith('NM_000371')):
    cdna.append(ne.attrib.get('change',''))
  variants=sorted(set(x.attrib.get('Type','') for x in simple.findall('.//MolecularConsequence'))) if simple is not None else []
  item={
   'variation_id':vid,'vcv':v.attrib.get('Accession'),'name':v.attrib.get('VariationName'),
   'variant_type':v.attrib.get('VariationType'),'protein_change':pc,'cdna':';'.join(sorted(set(cdna))),
   'classification':cls,'review_status':review,'n_submitters':agg.attrib.get('NumberOfSubmitters') if agg is not None else '',
   'n_submissions':agg.attrib.get('NumberOfSubmissions') if agg is not None else '',
   'molecular_consequences':';'.join(variants),
   'chr':loc.attrib.get('Chr') if loc is not None else '', 'pos':loc.attrib.get('positionVCF') if loc is not None else '',
   'ref':loc.attrib.get('referenceAlleleVCF') if loc is not None else '',
   'alt':loc.attrib.get('alternateAlleleVCF') if loc is not None else '',
   'dbsnp':';'.join(sorted(set(x.attrib.get('ID','') for x in simple.findall('.//XRef[@DB="dbSNP"]') if x.attrib.get('Type')=='rs'))) if simple is not None else '',
   'traits':' | '.join(sorted(set(traits))),
  }
  # Keep current duplicates over previous archives.
  if vid not in items or v.findtext('RecordStatus')=='current': items[vid]=item
D=pd.DataFrame(items.values()).sort_values(['classification','protein_change'])
D.to_csv('/app/analysis/clinvar_ttr_unique.tsv',sep='\t',index=False)
print('files',len(files),'unique TTR records',len(D))
print(D.classification.value_counts(dropna=False).to_string())
print('\nreview status for P/LP')
plp=D[D.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
print(plp.review_status.value_counts().to_string())
print('\nP/LP top protein changes')
print(plp.protein_change.value_counts().head(30).to_string())
print('\nP/LP with cardiomyopathy/amyloid cardiomyopathy explicit')
mask=plp.traits.str.contains('cardiomyc|heart|cardiac',case=False,na=False)
print(mask.sum())
print('\nClass by explicit cardiomyopathy trait')
print(D.assign(cardio=D.traits.str.contains('cardiomyc|heart|cardiac',case=False,na=False)).groupby(['cardio','classification']).size().to_string())
