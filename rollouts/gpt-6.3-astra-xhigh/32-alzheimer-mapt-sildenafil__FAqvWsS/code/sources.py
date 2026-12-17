"""Inventory retained primary inputs, including variant URLs for archived datasets."""
import re,html,json,os,hashlib,sys,importlib.metadata as md
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
U={f:'https://aging.brain-map.org'+html.unescape(u) for f,u in re.findall('download="(.*?)" href="(.*?)"',Path('allen.html').read_text())};U.update({k:'https://aging.brain-map.org/api/v2/well_known_file_download/'+v for k,v in [('weights.csv','502318819'),('fpkm.zip','502999992')]});U.update(json.load(open('sea_urls.json')))
for f in Path().glob('GSE*'):
 a=f.name[:9];U[f.name]='https://ftp.ncbi.nlm.nih.gov/geo/series/'+a[:-3]+'nnn/'+a+('/matrix/'+a+'_series_matrix.txt.gz' if f.suffix=='.meta' else '/suppl/'+f.name)
U['check0']='https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&file=GSE254742_raw_counts_GRCh38.p13_NCBI.tsv.gz&acc=GSE254742'
U['tau_structures.json']='https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P10636';U['pde_structures.json']=U['tau_structures.json'].replace('P10636','O76074');U['via_list.json']='https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/VIA';U['sildenafil.sdf']='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/135398744/SDF';U['cid0']='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/sildenafil/cids/JSON';U['cid1']=U['sildenafil.sdf'].replace('135398744','135413523');U['pug6']='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastidentity/cid/135398744/cids/JSON?identity_type=same_connectivity';U['VIA.sdf']='https://files.rcsb.org/ligands/download/VIA_ideal.sdf';U['components.cif.gz']='https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz';U['1udt-sf.cif.gz']='https://files.rcsb.org/download/1UDT-sf.cif.gz'
for f in Path('cifs').glob('*.gz'):U[str(f)]='https://files.rcsb.org/download/'+f.name[:4].upper()+'.cif.gz'
for f in Path().glob('*.fasta'):U[str(f)]='https://rest.uniprot.org/uniprotkb/'+str(f)
for f in Path().glob('*validation.xml.gz'):U[str(f)]='https://files.wwpdb.org/pub/pdb/validation_reports/'+f.name[1:3]+'/'+f.name[:4]+'/'+str(f)
for f in Path().glob('aid*.json'):U[str(f)]='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+f.name.split('_')[0][3:]+'/description/JSON'
for f in Path('tables').glob('aid*.tsv*'):
 i=int(f.name.split('.')[0][3:]);k=i//1000*1000;U[str(f)]=f'https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Data/{k+1:07d}_{k+1000:07d}.zip#{i}.csv.gz' if str(f).endswith('.gz') else f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{i}/CSV'
with open('sources.tsv','w') as o:
 print('file','sha256_retained','source',sep='\t',file=o)
 for k,u in sorted(U.items()):print(k,hashlib.sha256(Path(k).read_bytes()).hexdigest(),u,sep='\t',file=o)
print(sys.version,'sources',len(U));Path('requirements.txt').write_text(''.join(f'{s}=={md.version(s)}\n' for s in 'numpy scipy statsmodels pandas pydeseq2 rdkit gemmi biopython matplotlib openpyxl requests'.split()))
