import gzip,xml.etree.ElementTree as ET,sys,os,json
for path in sys.argv[1:]:
 ndb=npep=nev=nsii=npass=0; dbids=set(); evdbs=set()
 for event,e in ET.iterparse(gzip.open(path,'rb'),events=('end',)):
  tag=e.tag.rsplit('}',1)[-1]
  if tag=='DBSequence': ndb+=1; dbids.add(e.attrib.get('id')); e.clear()
  elif tag=='Peptide': npep+=1; e.clear()
  elif tag=='PeptideEvidence': nev+=1; evdbs.add(e.attrib.get('dBSequence_ref')); e.clear()
  elif tag=='SpectrumIdentificationItem':
   nsii+=1; npass+=int(e.attrib.get('passThreshold')=='true' and e.attrib.get('rank')=='1'); e.clear()
  elif tag in ('cvParam','userParam','Modification','SubstitutionModification'): e.clear()
 out={'file':os.path.basename(path),'dbsequences':ndb,'peptides':npep,'peptide_evidence_records':nev,'proteins_with_peptide_evidence':len(evdbs),'spectrum_identification_items':nsii,'rank1_pass_threshold_items':npass}
 print(json.dumps(out,indent=1)); json.dump(out,open('/app/analysis/results/'+os.path.basename(path)+'.depth.json','w'),indent=1)
