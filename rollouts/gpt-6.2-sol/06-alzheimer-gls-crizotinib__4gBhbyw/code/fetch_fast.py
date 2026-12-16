from fetch import fetch
import concurrent.futures
S='https://lincs-dcic.s3.amazonaws.com/';N='https://www.ncbi.nlm.nih.gov/geo/'
pairs=[('gpl10558.soft',N+'query/acc.cgi?acc=GPL10558&targ=self&form=text&view=full'),('gpl96.soft',N+'query/acc.cgi?acc=GPL96&targ=self&form=text&view=full'),('gpl570.soft',N+'query/acc.cgi?acc=GPL570&targ=self&form=text&view=full'),('gse1297.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE1nnn/GSE1297/matrix/GSE1297_series_matrix.txt.gz'),('bradley.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33000/matrix/GSE33000_series_matrix.txt.gz'),('cpmeans.gz',S+'LINCS-sigs-2021/means/cp_mean_coeff_mat.tsv.gz'),('xprmeans.gz',S+'LINCS-sigs-2021/means/xpr_mean_coeff_mat.tsv.gz'),('lincs2017_genes.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/GSE92742_Broad_LINCS_gene_info.txt.gz?download=1')]
with concurrent.futures.ThreadPoolExecutor() as p:list(p.map(fetch,pairs))
