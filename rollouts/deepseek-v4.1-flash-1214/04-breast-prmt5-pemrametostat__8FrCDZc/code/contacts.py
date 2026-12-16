import math,collections
path='/app/analysis/downloads/pdb/9MGL.cif'
lig=[]; prot=collections.defaultdict(list); other=[]
for line in open(path):
    if not (line.startswith('ATOM  ') or line.startswith('HETATM ')): continue
    f=line.split(); group,typ,atom,comp,lasym,entity,x,y,z,occ=f[0],f[2],f[3],f[5],f[6],f[7],float(f[10]),float(f[11]),float(f[12]),float(f[13])
    rec=(typ,atom,comp,lasym,entity,int(f[16]) if f[16].isdigit() else None,x,y,z,occ,f[18])
    if comp=='A1BLM': lig.append(rec)
    elif group=='ATOM': prot[(lasym,entity)].append(rec)
    elif comp in ('MTA','SO4'): other.append(rec)
near=[]; hb=[]
for l in lig:
    if l[0]=='H': continue
    for (lasym,ent),atoms in prot.items():
      for a in atoms:
        if a[0]=='H': continue
        d=math.dist(l[6:9],a[6:9])
        if d<4.0: near.append((d,l[1],l[0],lasym,int(ent),a[5],a[2],a[1],a[0]))
        if d<3.5 and l[0] in ('N','O') and a[0] in ('N','O'):
            hb.append((d,l[1],l[0],lasym,int(ent),a[5],a[2],a[1],a[0]))
by=collections.defaultdict(list)
for x in near: by[(x[3],x[4],x[5],x[6])].append(x)
print('Ligand heavy atoms',sum(x[0]!='H' for x in lig),'PRMT5 atoms',len(prot[('A','1')]),'MEP50 atoms',len(prot[('B','2')]))
print('Residues within 4 A (min distance, number of distinct ligand-protein atom pairs at <4 A):')
for k,v in sorted(by.items(), key=lambda kv:min(x[0] for x in kv[1])):
 print(k,round(min(x[0] for x in v),2),len(set((x[1],x[7]) for x in v)))
print('\nPolar N/O distances <=3.5 A:')
for x in sorted(set(hb)): print(round(x[0],2),x[1:])
mta=[x for x in other if x[2]=='MTA' and x[0]!='H']
ds=sorted((math.dist(l[6:9],a[6:9]),l[1],a[1]) for l in lig if l[0]!='H' for a in mta)
print('\nNearest heavy-atom distance to MTA',round(ds[0][0],2),ds[0][1:])
# analogous contact residues for the cofactor analog MTA, to define pocket adjacency/overlap
mcontact=set()
for m in mta:
 for (lasym,ent),atoms in prot.items():
  for a in atoms:
   if a[0]!='H' and math.dist(m[6:9],a[6:9])<4.0 and lasym=='A':mcontact.add((a[5],a[2]))
icontact=set((x[5],x[6]) for x in near if x[3]=='A')
print('MTA contact residues <4 A:',sorted(mcontact))
print('Inhibitor contact residues <4 A:',sorted(icontact))
print('Shared contact residues:',sorted(mcontact & icontact))
