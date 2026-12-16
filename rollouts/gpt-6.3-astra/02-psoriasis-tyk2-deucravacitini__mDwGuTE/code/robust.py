s=open('cross.py').read();s=s.replace('exec("for ch', 'code=("for ch');exec(s)
exec(code.replace('x=X.mean(0);','''
   for _ in range(3):
    x=X.mean(0);y=Y.mean(0);u,_,v=np.linalg.svd((X-x).T@(Y-y));ok=np.linalg.norm((X-x)@u@v+y-Y,axis=1)<3;X=X[ok];Y=Y[ok]
   x=X.mean(0);''').replace('len(ix)','len(X)'))
