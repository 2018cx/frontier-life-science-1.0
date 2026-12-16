exec(open('fit.py').read().split('for stereo')[0]);from scipy.spatial.distance import cdist
dec=C.RWMol(m);dec.ReplaceAtom(1,C.Atom(6));dec=dec.GetMol();C.SanitizeMol(dec)
for stereo in EnumerateStereoisomers(dec):
 control=stereo is ctrl;ni=18 if control else 1;yrs=[18,0,12,14,19,16,3,15,2,10,9,8,7,4,5];ids=yrs if control else [1,5,4,7,2,17,18,15,10,6,8,13,16,14,9];s=C.AddHs(stereo);qs=A.EmbedMultipleConfs(s,32,randomSeed=94,numThreads=3);prop=A.MMFFGetMoleculeProperties(s);scores=[];N=stereo.GetNumAtoms();
 for q in qs:
  X=s.GetConformer(q).GetPositions();a=X[ids]-X[ids].mean(0);b=Y[yrs]-Y[yrs].mean(0);u,_,v=np.linalg.svd(a.T@b);rot=u@np.diag([1,1,np.linalg.det(u@v)])@v;Z=(X-X[ids].mean(0))@rot+Y[yrs].mean(0)
  for k,pt in enumerate(Z):s.GetConformer(q).SetAtomPosition(k,pt)
  for step in [0,1,2]:
   ff=A.MMFFGetMoleculeForceField(s,prop,confId=q)
   for i,j in zip(ids,yrs):
    t=ff.AddExtraPoint(*Y[j],fixed=True)-1;ff.AddDistanceConstraint(i,t,0,0,12.)
   if step:
    for j in np.where(cdist(Z[:N],R).min(0)<4.0)[0]:
     t=ff.AddExtraPoint(*R[j],fixed=True)-1
     for i in np.where(np.linalg.norm(Z[:N]-R[j],axis=1)<4)[0]:ff.AddDistanceConstraint(int(i),t,3.,100.,70.)
   ff.Initialize();status=ff.Minimize(maxIts=600);Z=s.GetConformer(q).GetPositions()
  D=cdist(Z[:N],R);scores.append([np.sqrt(((Z[ids]-Y[yrs])**2).sum()/len(ids)),D.min(),D[ni,idx].min(),q,status])
 good=[t for t in scores if not t[4] and t[1]>=2.7 and t[2]<=4];print(C.MolToSmiles(stereo),len(good),np.round(min(good or scores),3));best=min(good or scores);C.MolToMolFile(C.RemoveHs(s),'decoy'+str(stereo.GetAtomWithIdx(3).GetChiralTag())+'.mol',confId=best[3])
