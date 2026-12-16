import sys, os
sys.path.insert(0,'/app/analysis/pylib')
from dl import dl
Q = [
 ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131617/matrix/GSE131617-GPL5175_series_matrix.txt.gz","/app/data/raw/GSE131617-GPL5175_series_matrix.txt.gz"),
 ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE29nnn/GSE29652/matrix/GSE29652_series_matrix.txt.gz","/app/data/raw/GSE29652_series_matrix.txt.gz"),
 ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE106nnn/GSE106241/matrix/GSE106241_series_matrix.txt.gz","/app/data/raw/GSE106241_series_matrix.txt.gz"),
 ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164788/suppl/GSE164788_deduplicated_counts.csv.gz","/app/data/raw/GSE164788_deduplicated_counts.csv.gz"),
 ("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL570nnn/GPL570/annot/GPL570.annot.gz","/app/data/raw/GPL570.annot.gz"),
 ("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL5175nnn/GPL5175/annot/GPL5175.annot.gz","/app/data/raw/GPL5175.annot.gz"),
 ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113961/suppl/GSE113961_RAW.tar","/app/data/raw/GSE113961_RAW.tar"),
 ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118553/suppl/GSE118553_non-normalized_data.txt.gz","/app/data/raw/GSE118553_non-normalized_data.txt.gz"),
]
for u,o in Q:
    try:
        dl(u,o)
    except Exception as e:
        print("FAILED", u, repr(e), flush=True)
print("QUEUE DONE", flush=True)
