suppressPackageStartupMessages(library(oligo))
files <- c('/app/data/geo/raw/GSM307072.CEL','/app/data/geo/raw/GSM307031.CEL')
raw <- read.celfiles(files, pkgname='pd.hg.u133a.2')
for (i in seq_len(ncol(raw))) {
  cat('array',i,'\n')
  y <- rma(raw[,i,drop=FALSE], normalize=FALSE, background='RMA')
  cat(range(exprs(y)),'\n')
}
