import requests,os,concurrent.futures,pandas as pd
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/'
files=['GSE92742_Broad_LINCS_gene_info.txt.gz','GSE92742_Broad_LINCS_inst_info.txt.gz','GSE92742_Broad_LINCS_sig_info.txt.gz']
os.makedirs('/app/data/GSE92742',exist_ok=True)
def one(f):
 r=requests.get(base+f,timeout=300);r.raise_for_status();open('/app/data/GSE92742/'+f,'wb').write(r.content);return f,len(r.content)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
 for r in pool.map(one,files):print('download',r,flush=True)
p='/app/data/GSE92742/'
d=pd.read_csv(p+'GSE92742_Broad_LINCS_inst_info.txt.gz',sep='\t')
print('instance columns',list(d.columns));
print(d[d.astype(str).apply(lambda x:x.str.contains('crizotinib',case=False).any(),axis=1)].to_string(index=False))
d=pd.read_csv(p+'GSE92742_Broad_LINCS_sig_info.txt.gz',sep='\t')
print('signature columns',list(d.columns));
print(d[d.astype(str).apply(lambda x:x.str.contains('crizotinib',case=False).any(),axis=1)].to_string(index=False))
g=pd.read_csv(p+'GSE92742_Broad_LINCS_gene_info.txt.gz',sep='\t')
print('genes',g.head().to_string(index=False));print(g[g.astype(str).apply(lambda x:x.str.fullmatch('GLS',case=False).any(),axis=1)].to_string(index=False))
