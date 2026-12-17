"""Contrast alternate experimental TYK2 conformers with rigidly overlaid JAK JH2 domains."""
from structure import *
from Bio import SeqIO
seq=str(SeqIO.read(D/'TYK2.fasta','fasta').seq)
print('TYK2 P29597 sequence match 6NZP-A:',sum(seq[r.id[1]-1]==seq1(r.resname) for r in ref),'of',len(ref))
models2=models+[('4OLI','A',566,870),('5C03','A',556,871),('6NZQ','A',575,869)]
res=[]
for id,chain,lo,hi in models2:
 st=t if id=='6NZP' else structure(id); q=prot(st[chain],lo,hi)
 aln=aligner.align(''.join(seq1(r.resname) for r in ref),''.join(seq1(r.resname) for r in q))[0]
 pairs=[(ref[i],q[j]) for i,j in aln.indices.T if i>=0 and j>=0 and ref[i].id[1] in near]
 base=coords([r['CA'] for r,s in pairs]);mov=coords([s['CA'] for r,s in pairs]);pa=heavy(a for r in q for a in r.get_atoms())
 for mode in ['contacts_only','trim_2A']:
  keep=np.array([r.id[1] in contact_A if mode=='contacts_only' else True for r,s in pairs]);
  for _ in range(10):
   x=mov[keep];y=base[keep];u,_,v=np.linalg.svd((x-x.mean(0)).T@(y-y.mean(0)));rot=u@np.diag([1,1,np.linalg.det(u@v)])@v
   align=lambda x0:(x0-x.mean(0))@rot+y.mean(0);residual=np.linalg.norm(align(mov)-base,axis=1)
   if mode=='contacts_only' or (residual[keep]<2).all():break
   keep=keep&(residual<2)
  dist=cdist(coords(LA),align(coords(pa))); cap=dist.min(axis=0);cl=[(atomstr(a),round(float(v),2)) for a,v in zip(pa,cap) if v<2]
  res.append(dict(id=id,chain=chain,mode=mode,n_CA=keep.sum(),rmsd=np.sqrt(np.mean(residual[keep]**2)),clashes=len(cl),min_distance=cap.min(),close_atoms=','.join(a for a,d in cl)))
  if id=='4OLI' and mode=='trim_2A':
   catalytic=heavy(a for r in prot(st[chain],888,1187) for a in r.get_atoms());print('4OLI transferred pose distance to nearest catalytic-domain atom',cdist(coords(LA),align(coords(catalytic))).min())
result=pd.DataFrame(res);print(result.round(3).to_string(index=False));result.to_csv(A/'overlay_sensitivity.csv',index=False)
