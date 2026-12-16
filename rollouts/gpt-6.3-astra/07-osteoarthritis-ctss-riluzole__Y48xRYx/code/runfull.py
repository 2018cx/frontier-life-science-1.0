import glob,time,subprocess
while len(glob.glob('full/*.csv'))!=7:time.sleep(3)
for i in ['scfull','robust']:
 with open(i+'.log','w') as f:subprocess.run(['python',i+'.py'],stdout=f,check=True)
