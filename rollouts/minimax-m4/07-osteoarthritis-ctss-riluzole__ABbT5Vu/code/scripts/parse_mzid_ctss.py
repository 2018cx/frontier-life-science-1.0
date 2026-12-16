import gzip,xml.etree.ElementTree as ET,sys,json,collections,os
for path in sys.argv[1:]:
 target='P25774'; db={}; peptides={}; evidences={}; psm=collections.Counter(); ranks=collections.Counter(); target_db=set(); target_desc={}
 for event,e in ET.iterparse(gzip.open(path,'rb'),events=('end',)):
  tag=e.tag.rsplit('}',1)[-1]
  if tag=='DBSequence':
   acc=e.attrib.get('accession'); dbid=e.attrib.get('id')
   if acc==target:
    target_db.add(dbid); desc=[c.attrib.get('value') for c in e if c.tag.rsplit('}',1)[-1]=='cvParam' and c.attrib.get('name')=='protein description']; target_desc[dbid]=desc
   e.clear()
  elif tag=='Peptide':
   peptides[e.attrib.get('id')]=e.attrib.get('sequence'); e.clear()
  elif tag=='PeptideEvidence':
   if e.attrib.get('dBSequence_ref') in target_db: evidences[e.attrib.get('id')]=(e.attrib.get('peptide_ref'),e.attrib.get('dBSequence_ref'),e.attrib.get('start'),e.attrib.get('end'))
   e.clear()
  elif tag=='SpectrumIdentificationItem':
   pep=e.attrib.get('peptide_ref'); rank=int(e.attrib.get('rank','0')); ranks[pep]+=1
   if pep in {v[0] for v in evidences.values()} and e.attrib.get('passThreshold')=='true' and rank==1: psm[pep]+=1
   e.clear()
  elif tag in ('cvParam','userParam','Modification','SubstitutionModification'):
   e.clear()
 target_peps=sorted({v[0] for v in evidences.values()})
 out={'file':os.path.basename(path),'target_accession':target,'target_dbsequence_found':bool(target_db),'target_descriptions':target_desc,'n_peptide_evidence_records':len(evidences),'n_distinct_target_peptides':len(target_peps),'n_rank1_pass_threshold_psms':sum(psm.values()),'target_peptides':[{'sequence':peptides.get(p),'psms':psm.get(p,0),'evidence_count':sum(1 for v in evidences.values() if v[0]==p)} for p in target_peps]}
 print(json.dumps(out,indent=1)); json.dump(out,open('/app/analysis/results/'+os.path.basename(path)+'.CTSS.json','w'),indent=1)
