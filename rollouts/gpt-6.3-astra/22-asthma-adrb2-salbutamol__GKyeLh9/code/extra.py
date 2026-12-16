from fetch import *
u={'allcounts.tsv.gz':'https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&file=GSE52778_raw_counts_GRCh38.p13_NCBI.tsv.gz&acc=GSE52778','all2.tsv.gz':'https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE52778&format=file&type=rnaseq_counts&file=GSE52778_raw_counts_GRCh38.p13_NCBI.tsv.gz','gene.gz':'https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz','synonyms':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2083/synonyms/JSON','r3.gz':'https://duffel.rail.bio/recount3/human/data_sources/sra/gene_sums/51/SRP033351/sra.gene_sums.SRP033351.G026.gz','r3meta.gz':'https://duffel.rail.bio/recount3/human/data_sources/sra/metadata/51/SRP033351/sra.sra.SRP033351.MD.gz'}
if __name__=='__main__':
 with cf.ThreadPoolExecutor(8) as e:
  for r in e.map(fetch,u.items()):print(r)
