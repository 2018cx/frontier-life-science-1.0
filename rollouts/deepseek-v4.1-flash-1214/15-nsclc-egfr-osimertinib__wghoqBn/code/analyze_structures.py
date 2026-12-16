import json,math,re,glob,os
out=[]
for pid in ['4ZAU','6JWL','6JXT','6JX0','6LUD']:
 lines=open(f'/app/analysis/pdb/{pid}.pdb').read().splitlines()
 sgs=[]; lig=[]; prot=[]; links=[]
 for l in lines:
  if l.startswith('LINK') and 'CYS A 797' in l and 'YY3' in l: links.append(l)
  if l.startswith(('ATOM  ','HETATM')):
   try:
    xyz=(float(l[30:38]),float(l[38:46]),float(l[46:54])); res=l[17:20].strip(); chain=l[21]; rn=int(l[22:26]); atom=l[12:16].strip()
   except: continue
   if l.startswith('ATOM  ') and chain=='A' and res!='YY3': prot.append((res,rn,atom,xyz))
   if l.startswith('ATOM  ') and res=='CYS' and chain=='A' and rn==797 and atom=='SG': sgs.append((l[16],xyz))
   if l.startswith('HETATM') and res=='YY3' and chain=='A' and rn==1101: lig.append((atom,xyz))
 minds=sorted((math.dist(s[1],a[1]),a[0],s[0]) for a in lig for s in sgs) if sgs else [(float('nan'),'NA','NA')]
 contacts=[]
 for res,rn,atom,p in prot:
  d=min(math.dist(p,q) for _,q in lig)
  if d<4.0: contacts.append((res,rn,d))
 e=json.load(open(f'/app/analysis/pdb_entries/{pid}.json'))
 title=e.get('struct',{}).get('title','')
 resol=e.get('rcsb_entry_info',{}).get('resolution_combined',[None])[0]
 out.append((pid,title,resol,minds[0][0],len(links),len(set((r,n) for r,n,d in contacts))))
 print(pid,'res',resol,'minSG',round(minds[0][0],3),minds[0][1:],'LINK',len(links),'contacts',out[-1][-1])
with open('/app/analysis/structure_metrics.tsv','w') as f:
 f.write('pdb\ttitle\tresolution_A\tmin_SG_to_YY3_A\tC797_link_rows\tprotein_residues_within_4A\n')
 for x in out:f.write('\t'.join(str(v) for v in x)+'\n')
