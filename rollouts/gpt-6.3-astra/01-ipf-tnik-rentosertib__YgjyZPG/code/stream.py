import time,os,sys
with open('matrix.gz','rb') as f:sys.stdout.buffer.write(f.read(104000000))
for i in range(104000000,1076137992,8000000):
 f='part'+str(i);n=min(8000000,1076137992-i)
 while not os.path.exists(f) or os.stat(f).st_size<n:time.sleep(1)
 sys.stdout.buffer.write(open(f,'rb').read())
