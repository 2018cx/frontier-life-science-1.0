import pandas as pd,xml.etree.ElementTree as ET,glob,os,re,json
x=pd.read_excel('/app/data/raw/pride/PXD027747_mouse.xlsx');x=x[x['Mouse ID'].notna()].copy();x['MS file .RAW']=x['MS file .RAW'].astype(str)
# map mzid counts
rows=[]
for f in glob.glob('/app/data/raw/pride/PXD027747/*.mzid'):
 root=ET.parse(f).getroot();db={}
 for d in root.iter():
  if d.tag.endswith('DBSequence'):db[d.get('id')]=d.get('accession')
 found=[]
 for pdh in root.iter():
  if pdh.tag.endswith('ProteinDetectionHypothesis'):
   ref=pdh.get('dBSequence_ref') or pdh.get('DBSequence_ref');acc=db.get(ref,'')
   if 'TTR' in acc.upper() or 'P02766' in acc.upper() or 'TTHY' in acc.upper():
    found.append((acc,len([z for z in pdh.iter() if z.tag.endswith('PeptideHypothesis')])))
 rows.append({'mzid':os.path.basename(f).replace('.mzid',''),'ttr_peptide_hypotheses':sum(z[1] for z in found),'ttr_accession':';'.join(z[0] for z in found)})
mz=pd.DataFrame(rows)
x['mzid']=x['MZID'].astype(str);out=x.merge(mz,on='mzid',how='left');out.to_csv('/app/analysis/tables/PXD027747_mouse_TTR_evidence.tsv',sep='\t',index=False);print(out[['Mouse ID','Transgenic line','Mouse TTR genotype','Age','Seeded or un-seeded','Tissue','Amyloidotic?','Amyloid fibril protein','mzid','ttr_peptide_hypotheses']].to_string(index=False))
