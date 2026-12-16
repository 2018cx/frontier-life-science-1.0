import xml.etree.ElementTree as ET, glob, os, re, json, pandas as pd
ns={'mz':'http://psidev.info/psi/pi/mzIdentML/1.1'}
rows=[]
for f in sorted(glob.glob('/app/data/raw/pride/PXD027747/*.mzid')):
 try: root=ET.parse(f).getroot()
 except Exception as e: print('ERR',f,e); continue
 # db sequence descriptions
 db={}
 for d in root.iter():
  if d.tag.endswith('DBSequence'):
   db[d.get('id')]=d.get('accession')
 # protein detection hypotheses
 found=[]
 for pdh in root.iter():
  if pdh.tag.endswith('ProteinDetectionHypothesis'):
   ref=pdh.get('dBSequence_ref') or pdh.get('DBSequence_ref')
   acc=db.get(ref,'')
   if 'TTR' in acc.upper() or 'P02766' in acc.upper() or 'TTHY' in acc.upper():
    ph=[x for x in pdh.iter() if x.tag.endswith('PeptideHypothesis')]
    found.append((acc,len(ph),pdh.get('passThreshold')))
 # fallback any protein detection with TTR
 if not found:
  for d in root.iter():
   if d.tag.endswith('DBSequence') and ('TTR' in (d.get('accession') or '').upper() or 'P02766' in (d.get('accession') or '').upper()): found.append((d.get('accession'),0,None))
 rows.append({'file':os.path.basename(f),'ttr_hypotheses':len(found),'ttr_peptide_hypotheses':sum(x[1] for x in found),'accessions':';'.join(x[0] for x in found),'pass':';'.join(str(x[2]) for x in found)})
print(pd.DataFrame(rows).to_string(index=False))
json.dump(rows,open('/app/analysis/tables/mouse_mzid_ttr.json','w'),indent=1)
