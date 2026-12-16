exec(open('structure.py').read().split("for ch in 'AB'")[0])
for i in [362,684,928,1104]:
 print(i,[s[mp[i]-1]+str(mp[i]) if i in mp else '-' for s,mp in zip(seq,maps)])
for k in ['a2','jak1','p','apo']:
 c=chain(k);print(k,[(r.name,r.seqid.num) for r in c if r.het_flag=='H' and r.name!='HOH'][:5]);
