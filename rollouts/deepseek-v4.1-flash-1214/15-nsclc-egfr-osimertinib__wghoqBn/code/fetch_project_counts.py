import concurrent.futures,os,subprocess
entries=[
'H2405_c906R1','A549_c906R3','H1944_c906R2','H358_c906R3','H2405_c906R2','H23_c906R2','H1975_c906R4','H358_c906R2','H1650_c906R1','H322M_c906R2','A549_c906R2','H1299_c906R2','H1944_c906R3','H1975_c906R6','H2405_c906R3','HOP62_c906R2','H1944_c906R1','PC14_c906R1','PC14_c906R2','HOP62_c906R3','H1650_c906R3','H23_c906R1','H322M_c906R1','H1299_c906R3','H1650_c906R2','H1299_c906R1','H358_c906R1','H1975_c906R5','H322M_c906R3','HOP62_c906R1','PC14_c906R3','H23_c906R3']
def one(x):
 out=f'/app/analysis/counts/{x}.tsv.gz'
 if os.path.exists(out) and os.path.getsize(out)>1000000:return x,'exists'
 os.makedirs('/app/analysis/counts',exist_ok=True)
 subprocess.run(['python','/app/analysis/remote_zip.py',x+'.read_count.tsv.gz',out],check=True,stdout=subprocess.DEVNULL)
 return x,os.path.getsize(out)
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for x,n in ex.map(one,entries):print(x,n,flush=True)
