import os,copy,numpy as np,pandas as pd
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
BASE='/app/analysis'; PDB=os.path.join(BASE,'pdb'); AA3=set(['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'])
def residues(chain): return [r for r in chain if r.id[0]==' ' and r.resname in AA3]
def atoms(reslist):
 out=[]
 for r in reslist:
  for a in r:
   if a.element!='H': out.append((r,a))
 return out
def contacts(model,ab,her2,cut=4.0):
 ar=[];hr=[]
 for c in ab: ar += [(c,r) for r in residues(model[c])]
 for c in her2: hr += [(c,r) for r in residues(model[c])]
 aa=atoms([r for _,r in ar]); ha=atoms([r for _,r in hr]); A=np.array([a.coord for _,a in aa]); H=np.array([a.coord for _,a in ha]); pairs=[]
 for i in range(0,len(A),500):
  d=np.linalg.norm(A[i:i+500,None,:]-H[None,:,:],axis=2); ii,jj=np.where(d<=cut)
  pairs += [(i+int(x),int(y),float(d[x,y])) for x,y in zip(ii,jj)]
 rp={}
 for i,j,dist in pairs:
  k=((aa[i][0].get_parent().id,aa[i][0].id[1],aa[i][0].id[2],aa[i][0].resname),(ha[j][0].get_parent().id,ha[j][0].id[1],ha[j][0].id[2],ha[j][0].resname)); rp[k]=min(dist,rp.get(k,1e9))
 return len(pairs),len(rp),set(k[1] for k in rp),min(p[2] for p in pairs)
rows=[]
for pid,ab,her2 in [('6OGE',['D','E'],['A']),('8PWH',['A','B'],['E']),('8Q6J',['A','B'],['E']),('6OGE',['B','C'],['A']),('8PWH',['C','D'],['E']),('8Q6J',['C','D'],['E'])]:
 st=MMCIFParser(QUIET=True).get_structure(pid,os.path.join(PDB,pid+'.cif')); n,npair,setr,md=contacts(st[0],ab,her2)
 rows.append({'pdb':pid,'antibody':'trastuzumab' if ab in [['D','E'],['A','B']] else 'pertuzumab','ab_chains':','.join(ab),'her2_chain':','.join(her2),'atom_pairs_4A':n,'residue_pairs_4A':npair,'her2_contact_residues':len(setr),'min_distance_A':md,'her2_residues':';'.join(f'{x[0]}:{x[1]}:{x[3]}' for x in sorted(setr))})
r=pd.DataFrame(rows); print(r.drop(columns=['her2_residues']).to_string(index=False));
# overlap trastuzumab vs pertuzumab within same structures
for pid in ['6OGE','8PWH','8Q6J']:
 t=r[(r.pdb==pid)&(r.antibody=='trastuzumab')].iloc[0]; p=r[(r.pdb==pid)&(r.antibody=='pertuzumab')].iloc[0]
 ts=set(x.split(':')[1] for x in t.her2_residues.split(';') if x); ps=set(x.split(':')[1] for x in p.her2_residues.split(';') if x); print(pid,'HER2 contact overlap',len(ts&ps),'trastuzumab',len(ts),'pertuzumab',len(ps),'union',len(ts|ps))
r.to_csv(os.path.join(BASE,'structure_antibody_control_interfaces.tsv'),sep='\t',index=False)
