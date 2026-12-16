import concurrent.futures,subprocess,os
url='https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx'
total=21330376; n=8; starts=[i*total//n for i in range(n)]+[total]
ips=['193.62.207.1','193.62.207.2','193.62.207.3','193.62.207.4','193.62.207.5','193.62.207.6']
def one(i):
 st,en=starts[i],starts[i+1]-1; exp=en-st+1; out=f'/app/analysis/gdsc_chunk_{i}.bin'
 for attempt in range(5):
  subprocess.run(['curl','-sS','--max-time','300','--resolve',f'cog.sanger.ac.uk:443:{ips[i%len(ips)]}','-r',f'{st}-{en}',url,'-o',out],check=False)
  if os.path.exists(out) and os.path.getsize(out)==exp:return i,exp
 raise RuntimeError((i,os.path.getsize(out) if os.path.exists(out) else None,exp))
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for x in ex.map(one,range(n)):print(x,flush=True)
out='/app/analysis/GDSC2_fitted.xlsx'
with open(out,'wb') as w:
 for i in range(n): w.write(open(f'/app/analysis/gdsc_chunk_{i}.bin','rb').read())
assert os.path.getsize(out)==total
print('assembled',os.path.getsize(out))
