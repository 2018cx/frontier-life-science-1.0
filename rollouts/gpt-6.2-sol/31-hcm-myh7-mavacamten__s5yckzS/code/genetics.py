from pathlib import Path
import gzip, json, collections, csv, re
import numpy as np
from Bio.Seq import Seq
from scipy.stats import fisher_exact
D=Path('/app/data/raw'); T=Path('/app/analysis/tables'); T.mkdir(exist_ok=True)
def fasta(p):return ''.join((D/p).read_text().splitlines()[1:])
ref=fasta('ensembl_region.fasta'); cds=fasta('ensembl_cds.fasta'); protein=fasta('MYH7.fasta'); t=json.loads((D/'ensembl_transcript.json').read_text());lo=t['Translation']['start'];hi=t['Translation']['end'];
coords=[p for e in sorted(t['Exon'],key=lambda e:-e['end']) for p in range(min(hi,e['end']),max(lo,e['start'])-1,-1)]
back={p:i for i,p in enumerate(coords)}; comp=str.maketrans('ACGT','TGCA');
assert ''.join(ref[p-23412732].translate(comp) for p in coords)==cds
assert str(Seq(cds).translate())==protein+'*'
print('Canonical translation matches genomic CDS and UniProt; amino acids',len(protein),'CDS bp',len(cds),'exons',len(t['Exon']))
def read(f):
 with gzip.open(D/f,'rt') as h:
  for l in h:
   row=l.rstrip().split('\t'); info=dict(s.split('=',1) if '=' in s else (s,True) for s in row[7].split(';'));yield int(row[1]),row[3],row[4],row[2],row[6],info

def change(p,r,a):
 if p not in back or len(r)!=1 or len(a)!=1 or r not in 'ACGT' or a not in 'ACGT':return None
 i=back[p]; assert r.translate(comp)==cds[i]; s=i//3*3; orig=cds[s:s+3]; new=orig[:i%3]+a.translate(comp)+orig[i%3+1:]; wt,alt=str(Seq(orig).translate()),str(Seq(new).translate());return (s//3+1,wt,alt,'syn' if wt==alt else 'stop' if alt=='*' else 'miss')
H={'Hypertrophic_cardiomyopathy','Hypertrophic_cardiomyopathy_1','Primary_familial_hypertrophic_cardiomyopathy','Familial_hypertrophic_cardiomyopathy_1','Cardiomyopathy,_hypertrophic'}
classify={'Pathogenic':'PLP','Likely_pathogenic':'PLP','Pathogenic/Likely_pathogenic':'PLP','Benign':'BLB','Likely_benign':'BLB','Benign/Likely_benign':'BLB','Uncertain_significance':'VUS','Conflicting_classifications_of_pathogenicity':'conflict'}
review={'reviewed_by_expert_panel','criteria_provided,_multiple_submitters,_no_conflicts','practice_guideline'}
gnom={}; unfiltered={}
for p,r,a,vid,filt,d in read('gnomad_MYH7.tsv.gz'):
 key=p,r,a; unfiltered[key]=filt
 if filt=='PASS':gnom[key]=d
rows=[]
for p,r,a,vid,filt,d in read('clinvar_MYH7.tsv.gz'):
 if 'MYH7:4625' not in d.get('GENEINFO','').split('|'):continue
 aach=change(p,r,a); g=gnom.get((p,r,a),{}); h=bool(H.intersection(d.get('CLNDN','').split('|')) or set(re.findall(r'MONDO:(?:MONDO:)?(\d+)',d.get('CLNDISDB',''))).intersection({'0005045','0008647'}));
 rows.append({'id':vid,'pos':p,'ref':r,'alt':a,'class':classify.get(d.get('CLNSIG'),'other'),'review':d.get('CLNREVSTAT',''),'hcm':h,'aa':aach[0] if aach else '', 'change':f'{aach[1]}{aach[0]}{aach[2]}' if aach else '', 'type':aach[-1] if aach else 'unmapped','AC':g.get('AC',''),'AN':g.get('AN',''),'AF':g.get('AF',''),'AF_grpmax':g.get('AF_grpmax',''),'pop_status':unfiltered.get((p,r,a),'no exact variant row'),'traits':d.get('CLNDN','')})
with (T/'clinical_variants.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
hr=[r for r in rows if r['hcm']]; print('myh7 all',len(rows),'HCM flagged aggregate clinical labels',collections.Counter(r['class'] for r in hr))
for r in rows:
 if r['id'] in {'14087','14089','14104','14098','43088'}:print('anchor',r)

def summary(name,r):
 a=[v['aa'] for v in r if v['type']=='miss']; print(name,'total',len(r),'consequences',collections.Counter(v['type'] for v in r),'missense<=800/tot',sum(x<=800 for x in a),len(a),'unique codons <=800/tot',len({x for x in a if x<=800}),len(set(a)), 'matched PASS',sum(v['pop_status']=='PASS' for v in r),'nonpass row',sum(v['pop_status'] not in ('PASS','no exact variant row') for v in r),'AF median among PASS',np.median(f) if (f:=[float(v['AF']) for v in r if v['AF']]) else None,'AF>=0.001',sum(float(v['AF'] or 0)>=0.001 for v in r))
for status in ('PLP','BLB','VUS','conflict'):
 summary(status,[r for r in hr if r['class']==status]);
 if status in ('PLP','BLB'):summary(status+' >=2 stars',[r for r in hr if r['class']==status and r['review'] in review]);
summary('HCM PLP panel',[r for r in hr if r['class']=='PLP' and r['review']=='reviewed_by_expert_panel'])
summary('non-HCM-tagged PLP',[r for r in rows if not r['hcm'] and r['class']=='PLP'])
hp=[r for r in hr if r['class']=='PLP']; print('HCM aggregate P/LP matched PASS:',[(r['change'],r['AF'],r['AF_grpmax']) for r in sorted([r for r in hp if r['AF']],key=lambda r:-float(r['AF']))[:10]]); print('HCM aggregate P/LP canonical stop:',[(r['id'],r['change'],r['traits']) for r in hp if r['type']=='stop'])
for cut in (780,800,840):
 opp=collections.Counter(); pop=collections.Counter(); clin=collections.Counter()
 for i,p in enumerate(coords):
  refb=cds[i].translate(comp)
  for a in set('ACGT')-{refb}:
   x=change(p,refb,a)
   if x[3]!='miss' or x[1]=='*':continue
   reg='head' if x[0]<=cut else 'rest';opp[reg]+=1
   d=gnom.get((p,refb,a));
   if d and 0<float(d['AF'])<0.0001:pop[reg]+=1
 for r in hp:
  if r['type']=='miss' and r['review'] in review:clin['head' if r['aa']<=cut else 'rest']+=1
 tab=[[clin['head'],clin['rest']],[pop['head'],pop['rest']]]
 print('cut',cut,'opportunities',dict(opp),'rare population',dict(pop),'high review HCM tag PLP',dict(clin),'descriptive OR',fisher_exact(tab).statistic)
