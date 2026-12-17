from pathlib import Path
import os,gemmi as g,numpy as np
from Bio import SeqIO,Align
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
os.chdir(Path(__file__).resolve().parent)
def get(x):return g.read_structure('cifs/'+x+'.cif.gz')[0]
for x,acc in [('1tbf','O76074'),('1xos','Q07343'),('1udt','O76074'),('2h42','O76074'),('1t9s','O76074')]:
 s=str(SeqIO.read(acc+'.fasta','fasta').seq);c=get(x)[0];seq=''.join(g.find_tabulated_residue(r.name).one_letter_code.upper() for r in c.get_polymer());a=Align.PairwiseAligner(mode='local',match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-.1).align(s,seq)[0];print(x,acc,'chain A length, identities, mismatches, first and last position',len(seq),a.counts().identities,a.counts().mismatches,a.aligned[0][0][0]+1,a.aligned[0][-1][-1]);
def get_coords(m,name):
 a={r.seqid.num:(r.name,np.array(r.get_ca().pos.tolist())) for r in m[0].get_polymer() if r.get_ca()};l=np.array([z.pos.tolist() for c in m if c.name=='A' for r in c if r.name==name for z in r if not z.is_hydrogen()]);return a,l
p,l=get_coords(get('1t9s'),'5GP');print('1T9S GMP atoms',len(l));
for x in ['1udt','1tbf','2h42']:
 q,w=get_coords(get(x),'VIA');ids=[i for i in p.keys()&q.keys() if p[i][0]==q[i][0]];u=np.array([p[i][1] for i in ids]);v=np.array([q[i][1] for i in ids]);rot,rssd=Rotation.align_vectors(u-u.mean(0),v-v.mean(0));t=rot.apply(w-v.mean(0))+u.mean(0);d=cdist(l,t);print(x,'aligned, ca_rmsd, VIA atoms <2A from GMP, min',len(ids),rssd/np.sqrt(len(ids)),(d.min(0)<2).sum(),d.min())
