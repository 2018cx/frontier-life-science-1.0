import sys
sys.path.insert(0,'/app/analysis/scripts')
from structure_interfaces import Struct,summarize_pairs
u=Struct('/app/analysis/data/pdb/6UMG_coordinates.json'); g=Struct('/app/analysis/data/pdb/6E3Y_coordinates.json')
cu,_=u.contact_matrix(['H','L'],['C','R'],4.5); _,ep=summarize_pairs(cu)
ep={'CALCRL':{(r,s) for ch,r,s in ep if ch=='C'},'RAMP1':{(r,s) for ch,r,s in ep if ch=='R'}}
cp,_=g.contact_matrix(['P'],['R','E'],4.5); _,rc=summarize_pairs(cp)
cg={'CALCRL':{(r,s) for ch,r,s in rc if ch=='R'},'RAMP1':{(r,s) for ch,r,s in rc if ch=='E'}}
for k in ['CALCRL','RAMP1']:
 ov=ep[k]&cg[k]
 print(k,'antibody_contact',len(ep[k]),'CGRP_contact',len(cg[k]),'shared',len(ov),'fraction_epitope_shared',round(len(ov)/len(ep[k]),3),'shared_residues',','.join(r+s for r,s in sorted(ov,key=lambda x:int(x[0]))))
