from fetch import f
from concurrent.futures import ThreadPoolExecutor
j={
'GSE152418_counts.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152418/suppl/GSE152418_p20047_Study1_RawCounts.txt.gz',
'GSE157103_tpm.tsv.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157103/suppl/GSE157103_genes.tpm.tsv.gz',
'GSE157103_ec.tsv.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157103/suppl/GSE157103_genes.ec.tsv.gz',
'ensembl.gtf.gz':'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_35/gencode.v35.annotation.gtf.gz',
'PXD018117.json':'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD018117/files?pageSize=100',
'PXD020222.json':'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD020222/files?pageSize=100',
'ccd_inchikey.tsv.gz':'https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz',
'PRD_covid.html':'https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/05/PXD018117/',
}
if __name__=='__main__':
 from fetch import D
 with ThreadPoolExecutor() as e:list(e.map(f, [(n,u) for n,u in j.items() if not (D/n).exists()]))
