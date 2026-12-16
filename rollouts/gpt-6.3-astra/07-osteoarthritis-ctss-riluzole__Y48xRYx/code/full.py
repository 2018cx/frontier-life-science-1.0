import glob,gzip,numpy as np,pandas as pd,os,time
exec(open('cells.py').read().split('def get')[0]);os.makedirs('full',exist_ok=True)
for f in sorted(glob.glob('GSM52*mtx.gz')):
 name=f.split('_')[1];out='full/'+name+'.csv'
 if os.path.exists(out):continue
 expected=int(next(l.split()[-1] for l in open('more.log') if l.startswith(f+' ')))
 while os.path.getsize(f)<expected:time.sleep(3)
 g=pd.Index(pd.read_csv(f.replace('matrix.mtx','features.tsv'),sep='\t',header=None)[1]);idx=np.array([list(g).index(i) for i in genes]);h=gzip.open(f);next(h);next(h);nr,nc,nnz=map(int,next(h).split());assert (idx>=0).all();assert len(g)==nr
 key=np.zeros(nr,dtype=int);key[idx]=np.arange(1,len(idx)+1);mt=g.str.startswith('MT-');arr=np.zeros((len(idx)+1,nc),int);tot=np.zeros((3,nc));ct=0
 while True:
  b=h.read(10000000)+h.readline()
  if not b:break
  r,c,v=np.fromstring(b.decode(),dtype=np.int32,sep=' ').reshape(-1,3).T;r-=1;c-=1;ct+=len(r);sel=key[r]>0;np.add.at(arr,(key[r[sel]],c[sel]),v[sel]);tot+=np.array([np.bincount(c,weights=w,minlength=nc) for w in [v,None,v*mt[r]]])
 assert ct==nnz;d=pd.DataFrame(arr[1:].T,columns=genes);d['umi'],d['ng'],d['mt']=tot;d.mt/=d.umi;d['id']=name;assert np.allclose(d.iloc[:1000,:-1],pd.read_csv(name+'.csv',index_col=0).iloc[:,:-1]);d.to_csv(out);print(name,nc,ct,d.CTSS.sum(),flush=True)
