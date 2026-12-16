exec(open('structure.py').read().split("for ch in 'AB'")[0])
for k in range(4):
 s=seq[k];start=maps[k][898]-1;al=align.align(seq[0][589:866],s[start:])[0];maps[k]={i+590:j+start+1 for i,j in zip(*al.indices) if min(i,j)>=0}
exec("for ch in 'AB':"+open('structure.py').read().split("for ch in 'AB':")[1].split('for file in')[0].replace("[('p',0,'B'),('apo',0,'A'),('jak1',1,'A'),('jak1',1,'B'),('a2',2,'A')]","[('kin',0,'A'),('apo',0,'A'),('a1',1,'A')]"))
