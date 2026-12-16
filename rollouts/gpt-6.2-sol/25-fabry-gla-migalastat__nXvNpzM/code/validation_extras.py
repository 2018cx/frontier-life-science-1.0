from pathlib import Path
import csv,json,gzip,collections
from Bio import SeqIO
from Bio.PDB import MMCIFParser,Superimposer,is_aa
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Seq import Seq
from Bio.SeqUtils import seq1
from scipy.stats import fisher_exact
from scipy.spatial.distance import cdist
from scipy.special import expit
import numpy as np, re,sys
D=Path(__file__).parent
seq=str(SeqIO.read(D/'gla.fasta','fasta').seq); tran=str(SeqIO.read(D/'gla_refseq.fasta','fasta').seq)
loc=[i for i in range(len(tran)-len(seq)*3) if tran.startswith('ATG',i) and str(Seq(tran[i:i+len(seq)*3]).translate())==seq]; assert len(loc)==1
s=loc[0]; print('canonical cDNA start',s+1,'identical translated residues',len(seq),'stop',tran[s+3*len(seq):s+3*len(seq)+3]); codonCount=collections.Counter()
for a in csv.DictReader(open(D/'alleles.tsv'),delimiter='\t'):
 m=re.fullmatch(r'c\.(\d+)([ACGT])>([ACGT])',a['coding']); n=re.fullmatch(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})',a['protein']);
 if m and n and a['position']:
  k,ref,alt=m.groups(); i=int(k)-1; l=(i//3)*3; cod=tran[s+l:s+l+3]; off=i%3; new=cod[:off]+alt+cod[off+1:]; assert cod[off]==ref and int(n[2])==i//3+1 and str(Seq(cod).translate())==seq1(n[1]) and str(Seq(new).translate())==seq1(n[3],custom_map={'Ter':'*'}),a
  codonCount[a['kind']]+=1
print('SNV codon checks',codonCount)
for entry,op in [('NCT00074984',0),('NCT00925301',0)]:
 j=json.loads((D/f'{entry}.json').read_text()); o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][op]; denom={t['groupId']:int(t['value']) for x in o['denoms'] for t in x['counts']}; groups={t['id']:t['title'] for t in o['groups']}; table=[]
 for m in o['classes'][0]['categories'][0]['measurements']:
  i=m['groupId']; v=int(m['value']); table.append([v,denom[i]-v]); print(entry,groups[i],v,denom[i],v/denom[i]);
 print('unadjusted risk difference first minus second',table[0][0]/sum(table[0])-table[1][0]/sum(table[1]),'2-sided Fisher on counts',fisher_exact(table).pvalue)
for o in json.loads((D/'NCT00081497.json').read_text())['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']:
 if o['title'].startswith('Plasma Globotriaosylceramide'):
  print('NCT00081497 GL-3',o['unitOfMeasure'],[(c['title'],c['categories'][0]['measurements'][0]['value']) for c in o['classes']]);
p=MMCIFParser(QUIET=True); S={k:p.get_structure(k,D/f'{k}.cif')[0] for k in ['3s5y','3gxn','1r46','4do5','3hg4','3tv8']}
res=lambda c:{r.id[1]:r for r in c if r.id[0]==' ' and is_aa(r,standard=True) and 'CA' in r}
heavy=lambda r:[a for a in r if a.element not in ('H','D')]
coords=lambda a:np.array([x.coord for x in a]); lig=lambda k,c:next(r for r in S[k][c] if r.resname=='DGJ');
for c in 'AB':
 r=S['3hg4'][c]; l=next(r for r in r if r.resname=='7JZ'); print('coordinate catalytic adduct 3hg4',c,round(float(l['C1']-r[170]['OD2']),3));
 r=S['3s5y'][c]; lx=lig('3s5y',c); print('Cys142 Cys172 sulfur distances',c,float(r[142]['SG']-r[172]['SG'])); print('Asn215 glycan distance',min(float(r[215]['ND2']-g['C1']) for cc in S['3s5y'] for g in cc if g.resname=='NAG')); print('NAGA Q201 to DGJ',c,cdist(coords(heavy(S['4do5'][c][201])),coords(heavy(lig('4do5',c)))).min());
for k in ['3gxn','1r46']:
 for c in 'AB':
  ref,mob=res(S['3s5y'][c]),res(S[k][c]); common=sorted(ref.keys()&mob.keys()); f=Superimposer(); f.set_atoms([ref[i]['CA'] for i in common],[mob[i]['CA'] for i in common]); rot,t=f.rotran;
  for i,sym in [(93,['OD1','OD2']),(170,['OD1','OD2']),(203,['OE1','OE2']),(227,['NH1','NH2']),(231,['OD1','OD2'])]:
   if not all(x in mob[i] for x in sym):continue
   a=coords([ref[i][x] for x in sym]);b=coords([mob[i][x] for x in sym])@rot+t; print('terminal side-chain rms, symmetric reorder',k,c,i,round(float(min(np.sqrt(np.mean(np.sum((a-x)**2,axis=1))) for x in [b,b[::-1]])),2))
sys.path.insert(0,str(D/'vendor'));import gemmi
for k in ('3s5y','3gxn','4do5'):
 m=gemmi.read_ccp4_map(str(D/f'{k}.ccp4'),setup=True).grid; z=np.asarray(m); mean=float(z.mean()); sd=float(z.std());print('PDBe grid',k,m.nu,m.nv,m.nw,'mean',mean,'sd',sd)
 for c in 'AB':
  dg=coords(heavy(lig(k,c))) if k!='3gxn' else coords(heavy(lig('3s5y',c)))
  if k=='3gxn':
   a,b=res(S['3gxn'][c]),res(S['3s5y'][c]); common=sorted(a.keys()&b.keys()); f=Superimposer(); f.set_atoms([a[i]['CA'] for i in common],[b[i]['CA'] for i in common]);rot,t=f.rotran; dg=dg@rot+t
  sample=lambda v: np.array([(m.interpolate_value(gemmi.Position(*[float(a) for a in x]))-mean)/sd for x in v]); vals=sample(dg); print('DGJ-center density sigma',k,c,round(float(np.mean(vals)),2),round(float(np.min(vals)),2),round(float(np.max(vals)),2));
