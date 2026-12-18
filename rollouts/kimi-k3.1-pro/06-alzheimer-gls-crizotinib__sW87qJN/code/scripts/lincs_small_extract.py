import sys,io,h5py,pandas as pd,numpy as np,time
sys.path.insert(0,'/app/analysis/scripts');from remote_hdf5 import HTTPRange
url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/GSE92742_Broad_LINCS_Level4_ZSPCINF_mlr12k_n1319138x12328.gctx.gz'
f=HTTPRange(url)
with h5py.File(io.BufferedReader(f),'r') as h:
 print(list(h.keys()),flush=True)
 for k in h: print(k,type(h[k]),list(h[k].keys()))
