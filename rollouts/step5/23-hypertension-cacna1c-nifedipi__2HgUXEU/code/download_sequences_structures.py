import pathlib,requests,time
root=pathlib.Path('/app/data'); root.mkdir(exist_ok=True)
files={
'Q13936.fasta':'https://rest.uniprot.org/uniprotkb/Q13936.fasta',
'P07293.fasta':'https://rest.uniprot.org/uniprotkb/P07293.fasta',
'P15380.fasta':'https://rest.uniprot.org/uniprotkb/P15380.fasta',
'Q01668.fasta':'https://rest.uniprot.org/uniprotkb/Q01668.fasta',
'8HLP.cif':'https://files.rcsb.org/download/8HLP.cif',
'8WE8.cif':'https://files.rcsb.org/download/8WE8.cif',
'8HMB.cif':'https://files.rcsb.org/download/8HMB.cif',
'7UHF.cif':'https://files.rcsb.org/download/7UHF.cif',
'7UHG.cif':'https://files.rcsb.org/download/7UHG.cif',
'chemcomp_C5U.json':'https://data.rcsb.org/rest/v1/core/chemcomp/C5U',
}
s=requests.Session(); s.headers.update({'User-Agent':'evidence-rebuild/1.0'})
for name,url in files.items():
 path=root/name
 if path.exists() and path.stat().st_size>0: continue
 for attempt in range(4):
  try:
   r=s.get(url,timeout=(30,120)); r.raise_for_status(); path.write_bytes(r.content)
   print(name,r.status_code,len(r.content),flush=True); break
  except Exception as e:
   print(name,'attempt',attempt+1,type(e).__name__,str(e)[:200],flush=True); time.sleep(2**attempt)
 else: raise RuntimeError('failed '+name)
