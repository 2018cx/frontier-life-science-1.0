from fetch import f
from concurrent.futures import ThreadPoolExecutor
j={
'PXD018117_quant.zip':'https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/03/PXD018117/20200318-qx-final.zip',
'PXD018117_samples.xlsx':'https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/03/PXD018117/SARSProteomeXchangeUploadSampleAnnotations.xlsx',
'gencode.basic.gtf.gz':'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_35/gencode.v35.basic.annotation.gtf.gz',
'4R6E.pdb':'https://files.rcsb.org/download/4R6E.pdb',
'niraparib.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/niraparib/record/SDF',
}
with ThreadPoolExecutor() as e:list(e.map(f,j.items()))
