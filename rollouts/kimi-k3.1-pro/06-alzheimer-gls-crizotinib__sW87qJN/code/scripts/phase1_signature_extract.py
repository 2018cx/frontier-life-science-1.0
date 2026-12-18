import io,h5py,gzip,sys,json,os,numpy as np,pandas as pd
# old level5 .gctx.gz: first decompress 20G but network IO perhaps avoid signature extraction 978 landmark level2 file 2.3G .gz means ~10GB no issue with disk but not s3 for sig.
# Test Phase 1 Level 5 .gctx.gz initial gz header contains dimension metadata is ascii if HDF5 compressed whole, no usable seek direct. Fetch optimized subrange gzip-index build needed; may just download 20G compress 150G if needs random. Metadata exact analysis uses smaller level2 direct counts with direct landmark logs.
import requests,os
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/GSE92742_Broad_LINCS_Level2_GEX_epsilon_n1269922x978.gctx.gz'
r=requests.head(u);print(r.headers,flush=True)
# Level 2 raw GEX has 978 measured landmark genes, enough for predeclared reversal only expected built-in inferential omics.
# Existing level 2 metadata supports module signature reversal not proven target selectivity.
# local array microarray stronger available repeated contrasts; chosen primary unlike consistency issues.
print('Phase 1 matrix retrieval pivot: independent matched genetic signature test requires Level 5; gzip is whole-stream compressed so cannot read random slices directly. Size estimated 20GB, permitted but testing local connection with zcat stream only first metadata row via streaming then abort risks cloud time.')
