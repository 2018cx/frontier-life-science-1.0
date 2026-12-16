import requests,concurrent.futures
s='https://lincs-dcic.s3.amazonaws.com/'
urls=[s+'LINCS-sigs-2021/gctx/cd-coefficient/'+t+'_coeff_mat.gctx' for t in ['cp','xpr','shRNA','oe']]+[s+'LINCS-sigs-2021/gmt/l1000_cp.gmt', s+'LINCS-sigs-2021/means/cp_mean_coeff_mat.tsv.gz',s+'LINCS-sigs-2021/means/xpr_mean_coeff_mat.tsv.gz','https://s3.amazonaws.com/lincs-dcic/sigcom-lincs-metadata/LINCS_small_molecules.tsv']
for line in open('data/raw/lin701.soft'):
 if line.startswith('!Series_supplementary_file') and ('sig_info' in line or 'gene_info' in line or 'pert_info' in line):urls.append(line.strip().split(' = ')[1].replace('ftp://','https://')+'?download=1')
def f(u):
 try:
  r=requests.get(u,headers={'Range':'bytes=0-100'},stream=True,timeout=12);print(r.status_code,r.headers.get('content-range'),r.headers.get('content-length'),u,next(r.iter_content(101),b'')[:30],flush=True)
 except Exception as e: print(str(e))
with concurrent.futures.ThreadPoolExecutor() as p:list(p.map(f,urls))
