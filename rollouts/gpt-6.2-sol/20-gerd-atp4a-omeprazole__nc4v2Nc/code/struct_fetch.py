import requests,concurrent.futures,pathlib
U={k:f'https://files.rcsb.org/download/{k.upper()}.cif' for k in ['5ylv','5ylw','6jxh','6jxi','6jxj','7w4n','7w4m','8y0p','8y0q']}
U.update({'nature1.html':'https://www.nature.com/articles/s41586-018-0003-8','nature1.pdf':'https://www.nature.com/articles/s41586-018-0003-8.pdf','calvete-case.html':'https://www.frontiersin.org/journals/medicine/articles/10.3389/fmed.2021.553110/full','pdbmeta':'https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/5ylu','uni-pig':'https://rest.uniprot.org/uniprotkb/P19156.fasta'})
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=12);print(k,r.status_code,len(r.content),flush=True)
  if r.ok:pathlib.Path('analysis/raw',k+('.cif' if len(k)==4 else '')).write_bytes(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,U.items()))
