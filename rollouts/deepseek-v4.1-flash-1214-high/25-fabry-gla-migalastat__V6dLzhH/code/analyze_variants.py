import json,re,collections,math,statistics
from Bio.PDB import PDBParser
import numpy as np
J=json.load(open('/app/analysis/clinvar_esummaries.json'))
AA3={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
# GLA-curated transcript records: distinguish GLA from overlapping readthrough gene
rows=[]
for v in J.values():
 txt=' '.join([v.get('title','')]+[x.get('variation_name','')+' '+x.get('cdna_change','') for x in v.get('variation_set',[])])
 if re.search(r'NM_000169|NP_000160|NG_007119|\(GLA\)|^GLA,',txt): rows.append(v)

def desc(v): return v.get('germline_classification',{}).get('description','')
def plp(v):
 d=desc(v); return ('Pathogenic' in d or 'Likely pathogenic' in d) and 'Conflicting' not in d

def exact_missense(title):
 m=re.search(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})(?=\))',title)
 if m and m.group(1) in AA3 and m.group(3) in AA3: return (int(m.group(2)),AA3[m.group(3)],m.group(1)+m.group(2)+m.group(3))
 return None
# structural residue distances in wild-type DGJ-bound 3S5Y chain B
parser=PDBParser(QUIET=True); st=parser.get_structure('x','/app/analysis/pdb/3S5Y.pdb'); ch=st[0]['B']
lig=[a for r in ch if r.resname=='DGJ' for a in r]
resd={}
for r in ch:
 if r.id[0]!=' ' or r.resname=='DGJ': continue
 md=min(float(np.linalg.norm(a.coord-l.coord)) for a in r for l in lig)
 resd[r.id[1]]=md
# collect P/LP variants and missense mapping
plps=[v for v in rows if plp(v)]
miss=[]; mapped=[]; categories=collections.Counter(); all_miss_type=collections.Counter()
for v in plps:
 t=v['title']; m=exact_missense(t); categories[v.get('obj_type')]+=1
 if m:
  pos,alt,name=m; rec={'title':t,'position':pos,'alt':alt,'ref3':m[2][:3],'classification':desc(v),'condition':';'.join(x.get('trait_name','') for x in v.get('germline_classification',{}).get('trait_set',[])),'distance_to_DGJ':resd.get(pos)}
  miss.append(rec)
  if pos in resd: mapped.append(rec)
# unique positions in P/LP missense
upos=sorted({x['position'] for x in mapped})
contacts=sorted([p for p in resd if resd[p]<=4])
within8=sorted([p for p in resd if resd[p]<=8])
def fisher(a,b,c,d):
 # one-sided-ish exact two-sided via hypergeometric sum
 n=a+b+c+d; r=a+b; k=a+c
 lo=max(0,r-(n-k)); hi=min(r,k)
 probs=[]
 for x in range(lo,hi+1):
  probs.append((math.comb(k,x)*math.comb(n-k,r-x))/math.comb(n,r))
 obs=(math.comb(k,a)*math.comb(n-k,r-a))/math.comb(n,r)
 return sum(p for p in probs if p<=obs+1e-15)
# compare unique mutated positions to structurally solved mature residues excluding DGJ positions
# 390 coordinates in best chain, but union structural residue positions from 3S5Y chain B in resd (including missing sidechains?)
all_solved=set(resd)
def table_for(group):
 group=set(group)&all_solved
 a=sum(x in group for x in upos); b=sum(x not in group for x in upos)
 c=len(group)-a; d=len(all_solved)-len(group)-b
 return {'mutated_positive':a,'mutated_negative':b,'unmutated_positive':c,'unmutated_negative':d,'odds_ratio':(a*d)/(b*c) if b*c else None,'two_sided_p':fisher(a,b,c,d)}
p=sum(x in set(contacts) for x in upos); q=sum(x in all_solved and x not in set(contacts) for x in upos)
fisher_contact=table_for(contacts); fisher_within8=table_for(within8)
# distance distribution
for lim in [4,6,8,10]: pass
# gnomAD exact substitution intersection
G=json.load(open('/app/analysis/gnomad_gla_r4.json'))['variants']
gmap=collections.defaultdict(list)
pat=re.compile(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})(?:$|fs|Ter)')
for g in G:
 m=pat.match(g.get('hgvsp') or '')
 if m and m.group(1) in AA3 and m.group(3) in AA3 and g.get('joint',{}).get('ac') is not None:
  gmap[(int(m.group(2)),AA3[m.group(3)])].append(g)
# Only exact missense: hgvsp must exactly p.Ref#Alt (no fs)
gmap={}
for g in G:
 m=re.fullmatch(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})',g.get('hgvsp') or '')
 if m and m.group(1) in AA3 and m.group(3) in AA3:
  gmap[(int(m.group(2)),AA3[m.group(3)])]=g
seen_g={}
for x in miss:
 key=(x['position'],x['alt']); key_u=(x['position'],x['alt'])
 # title could protein ref inconsistent impossible
 gg=gmap.get(key); seen_g[key_u]=gg
nonrec=[x for x in miss if x['condition'] and 'Fabry' not in x['condition']]
obs=sum(1 for k,g in seen_g.items() if g and g['joint']['ac']>0)
acs=[g['joint']['ac'] for g in seen_g.values() if g and g['joint']['ac']>0]
afs=[g['joint']['ac']/g['joint']['an'] for g in seen_g.values() if g and g['joint']['ac']>0 and g['joint']['an']]
# gnomAD coding counts
cons=collections.Counter()
for g in G:
 c=g.get('consequence_in_canonical_transcript') or []
 if 'protein_altering_variant' in c or 'missense_variant' in c or 'stop_gained' in c or 'frameshift_variant' in c or 'splice_acceptor_variant' in c or 'splice_donor_variant' in c: cons['protein_or_splice']+=1
 if any('missense' in x for x in c): cons['missense']+=1
 if 'stop_gained' in c or 'frameshift_variant' in c: cons['pred_lof']+=1
# top residues by P/LP protein consequences (missense + first positions from fs/Ter)
poscounts=collections.Counter(x['position'] for x in miss)
# broad mechanical categories
cat=collections.Counter()
for v in plps:
 t=v['title']
 if exact_missense(t): cat['exact missense']+=1
 elif 'fs' in t: cat['frameshift']+=1
 elif re.search(r'Ter(?:\s|\)|$)',t): cat['nonsense or complex truncating']+=1
 elif re.search(r'p\.[A-Z][a-z]{2}\d+(?:[A-Z][a-z]{2})?del(?:ins|$)',t): cat['in-frame deletion/insertion']+=1
 elif re.search(r'p\.=',t): cat['synonymous protein']+=1
 else: cat['splice/noncoding/no simple protein consequence']+=1
out={'date_source':'ClinVar Entrez summary via ESearch geneid 2717, retrieved in this run',
 'gene_query_records':len(J),'gla_transcript_records':len(rows),'classification_counts':collections.Counter(desc(v) for v in rows),
 'plp_total':len(plps),'plp_by_obj_type':categories,'plp_mechanical_categories':cat,
 'plp_exact_missense_records':len(miss),'plp_exact_missense_distinct_substitutions':len(seen_g),'plp_exact_missense_distinct_positions':len(set(x['position'] for x in miss)),
 'mapped_missense_records':len(mapped),'mapped_unique_positions':len(upos),'contact_positions_4A':contacts,'within8_positions':within8,
 'unique_positions_4A':sorted(set(upos)&set(contacts)),'unique_positions_within8A':sorted(set(upos)&set(within8)),
 'fisher_unique_position_contact_enrichment':fisher_contact,'fisher_unique_position_within8A_enrichment':fisher_within8,
 'gnomad_exact_missense_matches':sum(g is not None for g in seen_g.values()),'gnomad_matches_with_AC_gt0':obs,'gnomad_AC_values_positive':collections.Counter(acs),'gnomad_max_AF_positive':max(afs) if afs else 0,
 'gnomad_variant_record_count':len(G),'gnomad_consequence_counts':cons,'top_missense_positions':poscounts.most_common(15),
 'conditions_without_Fabry_in_plp_missense':len(nonrec)}
json.dump(out,open('/app/analysis/variant_analysis.json','w'),indent=2,default=list)
print(json.dumps(out,indent=2,default=list))
