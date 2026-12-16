from pathlib import Path
import xml.etree.ElementTree as E
import re,csv,json,collections,gzip
import numpy as np
from scipy.stats import fisher_exact,mannwhitneyu
from Bio import SeqIO
from Bio.SeqUtils import seq1,seq3
from Bio.Data.PDBData import residue_sasa_scales
D=Path(__file__).parent
allids=json.loads((D/'search').read_text())['esearchresult']['idlist']; opened=[]
for f in sorted((D/'clinical_records').glob('*.xml*')):
 with (gzip.open(f,'rb') if f.suffix=='.gz' else f.open('rb')) as src:
  for a in E.parse(src).findall('VariationArchive'): opened.append(a)
seen={a.get('VariationID') for a in opened}; print('retrieved',len(opened),len(seen),'expected',len(allids),'extras',len(seen-set(allids)),'missing',len(set(allids)-seen)); assert seen==set(allids)
seq=str(SeqIO.read(D/'gla.fasta','fasta').seq)
struct={int(x['position']):x for x in csv.DictReader(open(D/'gla_structure_map.tsv'),delimiter='\t')}
print('protein length',len(seq),'coordinate coverage both/either',sum(bool(x['A_DGJ_A'] and x['B_DGJ_A']) for x in struct.values()),sum(bool(x['A_DGJ_A'] or x['B_DGJ_A']) for x in struct.values()))
pattern=re.compile(r'^NM_000169\.3\(GLA\):(c\.[^ ]+)(?: \((p\..+)\))?$')
miss=re.compile(r'^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$'); stop=re.compile(r'^p\.([A-Z][a-z]{2})(\d+)Ter$')
pp={'Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'}; bb={'Benign','Likely benign','Benign/Likely benign'}
resolution={'criteria provided, multiple submitters, no conflicts','reviewed by expert panel','practice guideline'}
keep=[]; distributions=collections.Counter(); obs=[]; cases=[]
for a in opened:
 cr=a.find('ClassifiedRecord');
 if a.findtext('RecordStatus')!='current' or cr is None: continue
 allele=cr.find('SimpleAllele');
 if allele is None or not any(g.get('Symbol')=='GLA' for g in allele.findall('GeneList/Gene')): continue
 match=pattern.match(a.get('VariationName')); c,p=match.groups() if match else ('',''); p=p or ''
 agg=cr.find('Classifications/GermlineClassification'); rcv=[r for r in cr.findall('RCVList/RCVAccession') if any(t.get('DB')=='MedGen' and t.get('ID')=='C0002986' for t in r.findall('ClassifiedConditionList/ClassifiedCondition'))]; fab=next((r.find('RCVClassifications/GermlineClassification') for r in rcv if r.find('RCVClassifications/GermlineClassification') is not None),None)
 fclass=fab.findtext('Description') if fab is not None else ''; frev=fab.findtext('ReviewStatus') if fab is not None else ''; aclass=agg.findtext('Description') if agg is not None else ''; arev=agg.findtext('ReviewStatus') if agg is not None else ''
 if fclass: distributions['Fabry',fclass]+=1
 if aclass: distributions['aggregate',aclass]+=1
 if not ((m:=miss.match(p)) or (m:=stop.match(p))): pos=None
 else:
  ref,n,alt=m.groups();pos=int(n);
  if not (1<=pos<=len(seq)) or seq1(ref)!=seq[pos-1]:
   print('excluded coordinate',a.get('Accession'),p); pos=None;m=None
 def kind():
  if 'fs' in p:return 'frameshift'
  if stop.match(p):return 'stop gained'
  if m and seq1(ref)!=seq1(alt):return 'missense'
  if re.search(r'[+-][12](?!\d)',c):return 'canonical splice HGVS'
  if '=' in p:return 'synonymous HGVS'
  return 'other/unparsed'
 typ=kind(); st=struct.get(pos,{}); dist=[float(st[k]) for k in ['A_DGJ_A','B_DGJ_A'] if st.get(k)]; ra=st.get('sasa_A_A2')
 if ra: rsa=float(ra)/residue_sasa_scales['Wilke'][seq3(st['aa']).upper()]
 else: rsa=None
 keep.append((a.get('VariationID'),a.get('Accession'),rcv[0].get('Accession') if rcv else '',c,p,typ,fclass,frev,aclass,arev,pos,min(dist) if dist else None,rsa))
 if fclass not in pp: continue
 for sc in cr.findall('ClinicalAssertionList/ClinicalAssertion'):
  sa=sc.find('ClinVarAccession'); cc=sc.find('Classification');
  if cc is None: cc=sc.find('Classifications');
  for o in sc.findall('ObservedInList/ObservedIn'):
   s=o.find('Sample');
   if s is None:continue
   att={t.get('Type'):t.text for t in s.findall('SampleDescription/Attribute')+s.findall('AttributeSet/Attribute')}; fd=s.find('FamilyData'); seg=int(fd.get('NumFamiliesWithSegregationObserved','0')) if fd is not None else 0
   sex=s.findtext('Gender') or '';aff=s.findtext('AffectedStatus') or '';zyg=s.findtext('Genotype') or s.findtext('Zygosity') or ''
   desc=' '.join(' '.join(t.itertext()).strip() for t in o.findall('ObservedData') if t is not None)
   if seg or re.search(r'hemizyg|nmol|[<≤]\s*[0-9]+%|% of (?:normal|wild.type)|biopsy',desc,re.I):
    obs.append((a.get('Accession'),p,sa.get('Accession'),seg,aff,sex,zyg,str(att),desc))
   if seg or (sex and aff=='yes'): cases.append((a.get('Accession'),p,sa.get('Accession'),seg,aff,sex,zyg, E.tostring(s,encoding='unicode').replace('\n',' ')))
cols='id vcv rcv coding protein kind fabry_class fabry_review gl_class gl_review position dgJ_min_A rsa_chainA'.split()
for filename,header,data in [('alleles.tsv',cols,keep),('observations.tsv','vcv protein scv segregation_families affected sex zygosity attributes description'.split(),obs),('cases.tsv','vcv protein scv segregation_families affected sex zygosity sample_xml'.split(),cases)]:
 with open(D/filename,'w') as o:
  w=csv.writer(o,delimiter='\t'); w.writerow(header); w.writerows(data)
print('simple current GLA',len(keep)); print('class counts',sorted(distributions.items())); print('observations',len(obs),'structured segregation',sum(x[3]>0 for x in obs),'VCVs with segregation',len({x[0] for x in obs if x[3]>0}));
for x in obs:
 if x[3] or re.search(r'nmol|% of (?:normal|wild.type)',x[-1],re.I): print('obs',x[:7],x[-1][:400])
p1=[x for x in keep if x[6] in pp]; p2=[x for x in p1 if x[7] in resolution]; b1=[x for x in keep if x[8] in bb];b2=[x for x in b1 if x[9] in resolution];
for label,arr in [('P/all',p1),('P/strict',p2),('B/all',b1),('B/strict',b2)]:
 print(label,len(arr),collections.Counter(x[5] for x in arr))
 x=[t for t in arr if t[5]=='missense' and t[11] is not None]; s={t[10]:t for t in x}; near=[v for v in s.values() if v[11]<=4];far=[v for v in s.values() if v[11]>10];bur=[v for v in s.values() if v[12] is not None and v[12]<.10 and v[11]>10]; print(label,'missense mapped variants/positions',len(x),len(s),'contact sites',len(near),[t[10] for t in sorted(near,key=lambda v:v[10])],'far sites',len(far),'distal buried sites',len(bur),'median D',np.median([t[11] for t in s.values()]) if s else '-')
 def minsite(t):return (t[4],t[10],t[11],t[12]);
 if label.startswith('P/'):
  print('example distal buried',[(minsite(t),t[1]) for t in sorted(bur,key=lambda t:t[12])[:8]]);print('catalytic examples',[(minsite(t),t[1],t[7]) for t in x if t[10] in [170,231]])
for label,arr in [('P/all',p1),('P/strict',p2)]:
 pos={x[10] for x in arr if x[5]=='missense' and x[11] is not None}; non=[x for x in struct if x not in pos and (struct[x]['A_DGJ_A'] or struct[x]['B_DGJ_A'])]; close=lambda i:min(float(struct[i][x]) for x in ['A_DGJ_A','B_DGJ_A'] if struct[i][x])<=4
 table=[[sum(close(x) for x in pos),sum(not close(x) for x in pos)],[sum(close(x) for x in non),sum(not close(x) for x in non)]]; print('site-background (unadjusted)',label,table,fisher_exact(table))
for x in keep:
 if x[4] in ['p.Asp313Tyr','p.Arg118Cys','p.Ala143Thr','p.Asn215Ser','p.Arg356Trp','p.Arg301Gln'] and x[3]:print('control/exemplar',x)
