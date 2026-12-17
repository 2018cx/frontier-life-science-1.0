"""Recreate raw inputs for the analyses. Run from /app via python analysis/inputs.py.
The saved manifest records the byte hashes used; review any mismatch before replacing an archive version.
"""
from pathlib import Path
import hashlib,sys,requests,pandas as pd,importlib.metadata as md
A=Path(__file__).resolve().parent; D=A.parent/'data'; D.mkdir(exist_ok=True); (D/'geo').mkdir(exist_ok=True)
sources={}
for cls in ['Immune','Astrocyte','Sub-CA1','CA2-4','DG']:
 sources[D/f'SEAAD_{cls}.h5ad']=f'https://sea-ad-single-cell-profiling.s3.amazonaws.com/Multiregion_2026/pseudobulk_objects/SEAAD_{cls}_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad'
for reg in ['Hip-MEC','MTG','DFC']:
 sources[A/f'neuropath_{reg}.csv']=f'https://sea-ad-quantitative-neuropathology.s3.amazonaws.com/full-tabular-data/{reg}_all-values_aibs-ids_20250922.csv'
for f in ['disease','donor','library']:
 sources[A/f'SEA-AD_{f}.csv']=f'https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/metadata/SEA-AD-Multiregion-10X/20260801/{f}.csv'
act='https://aging.brain-map.org/'
sources[D/'ACT_rnaseq.zip']=act+'api/v2/well_known_file_download/502999992'
sources[A/'ACT_file_urls.csv']=act+'data/tbi_data_files.csv'
for k,v in [('donors','ApiTbiDonorDetail'),('metrics','ApiTbiDonorMetric'),('stains',"ApiColumnDefinition,rma::criteria,[api_class_name$il'*tbi*']")]:
 sources[A/f'ACT_{k}.csv']=act+'api/v2/data/query.csv?criteria=model::'+v+',rma::options[num_rows$eqall]'
geo='https://ftp.ncbi.nlm.nih.gov/geo/'
for i,fl in [('315250',['fpkm.anno.txt.gz','total_count.txt.gz']),('252010',['RAW.tar']),('190594',['normalized_data_with_detectionpvalues.txt.gz']),('146102',['Table_Normalized_counts_RN19132_AEC.txt.gz']),('146103',['Table_Normalized_counts_RN19132_NPh.txt.gz'])]:
 base=geo+f'series/GSE{i[:-3]}nnn/GSE{i}/';sources[D/f'geo/GSE{i}_family.soft.gz']=base+f'soft/GSE{i}_family.soft.gz'
 for f in fl:sources[(D if i=='315250' else D/'geo')/f'GSE{i}_{f}']=base+f'suppl/GSE{i}_{f}'
sources[D/'GPL10558.annot.gz']=geo+'platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz'
sources[D/'134821691.sdf']='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/record/SDF/?record_type=2d'
for f in ['6NZP.cif','4L00.cif','4FVQ.cif','8BA3.cif','4OLI.cif','5C03.cif','6NZQ.cif','6nzp-sf.cif.gz']:sources[D/f]='https://files.rcsb.org/download/'+f
sources[D/'LB7.cif']='https://files.rcsb.org/ligands/download/LB7.cif'
sources[D/'6nzp_validation.xml.gz']='https://files.rcsb.org/pub/pdb/validation_reports/nz/6nzp/6nzp_validation.xml.gz'
sources[D/'TYK2.fasta']='https://rest.uniprot.org/uniprotkb/P29597.fasta'
sources[D/'JAK3_AF.pdb']='https://alphafold.ebi.ac.uk/files/AF-P52333-F1-model_v6.pdb'
rows=[]
for file,u in sources.items():
 if not file.exists():
  print('Fetching',file.name,flush=True)
  with requests.get(u,stream=True,timeout=120) as r:
   r.raise_for_status();temp=file.with_suffix('.partial')
   with temp.open('wb') as f:
    for block in r.iter_content(2**20):f.write(block)
   temp.replace(file)
 with file.open('rb') as f: sha=hashlib.file_digest(f,'sha256').hexdigest()
 rows.append(dict(file=str(file.relative_to(A.parent)),url=u,bytes=file.stat().st_size,sha256=sha))
manifest=A/'inputs.tsv';new=pd.DataFrame(rows)
if manifest.is_file():
 prev=pd.read_csv(manifest,sep='\t');assert prev.equals(new),'Input versions differ from analysis/inputs.tsv'
else:new.to_csv(manifest,sep='\t',index=False)
print('Inputs:',len(rows),'bytes:',new.bytes.sum());print(new[['file','bytes']].to_string(index=False));
print(sys.version);print({m:md.version(m) for m in ['pandas','numpy','h5py','scipy','biopython','gemmi','rdkit','patsy','statsmodels','matplotlib','openpyxl']})
