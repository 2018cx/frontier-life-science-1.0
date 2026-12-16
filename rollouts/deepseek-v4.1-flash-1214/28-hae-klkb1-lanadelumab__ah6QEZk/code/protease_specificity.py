import json,glob,os,math
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy.stats import fisher_exact
klk=json.load(open('/app/analysis/raw/uniprot/KLK_family_search.json'))['results']
entries={e['primaryAccession']:e for e in klk}
for f in glob.glob('/app/analysis/raw/uniprot/*.json'):
 try:e=json.load(open(f))
 except:continue
 if 'primaryAccession' in e: entries[e['primaryAccession']]=e

def dom(e):
 f=[x for x in e.get('features',[]) if x['type']=='Domain' and 'Peptidase S1' in x.get('description','')]
 if f:
  # largest such domain
  f=max(f,key=lambda x:x['location']['end']['value']-x['location']['start']['value'])
 else:
  f=[x for x in e.get('features',[]) if x['type']=='Chain']
  f=sorted(f,key=lambda x:x['location']['end']['value']-x['location']['start']['value'],reverse=True)
  # for multi-chain zymogens the catalytic chain is generally the last/shortest, but skip if no Domain
  if not f:return None
  f=f[-1]
 a,b=f['location']['start']['value'],f['location']['end']['value']
 return a,b,e['sequence']['value'][a-1:b]
# restrict to protease-containing entries; deduplicate by accession
want=['KLKB1','KLK1','KLK2','KLK3','KLK4','KLK5','KLK6','KLK7','KLK8','KLK9','KLK10','KLK11','KLK12','KLK13','KLK14','KLK15','F11','F12','F9','F10','F7','F2','PLG','PRSS1']
D={}
for acc,e in entries.items():
 gn=(e.get('genes',[{}])[0].get('geneName',{}).get('value') or e.get('uniProtkbId','').split('_')[0])
 if gn not in want: continue
 x=dom(e)
 if x: D[gn]=(acc,x)
print('domain lengths',[(g,a,s,length) for g,(a,(b,c,length)) in []] if False else '')
ref_name='KLKB1'; ref=D[ref_name][1][2]
ref_start=D[ref_name][1][0]; ref_end=D[ref_name][1][1]
inter=set()
for k,v in json.load(open('/app/analysis/processed/interface_results.json')).items():
 if k.startswith(('4OGX','4OGY')): inter.update(v['antigen_contact_residues_4p5'])
cat={434,483,578}; noncat=inter-cat
print('reference',ref_name,len(ref),'domain UniProt',ref_start,ref_end,'interface',len(inter),sorted(inter),'noncatalytic',len(noncat))
aligner=PairwiseAligner(); aligner.mode='global'; aligner.substitution_matrix=substitution_matrices.load('BLOSUM62'); aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
rows=[]
for name,(acc,(a,b,seq)) in sorted(D.items()):
 if name==ref_name: continue
 al=aligner.align(ref,seq)[0]
 ral,tal=str(al[0]),str(al[1])
 assert len(ral)==len(tal)
 rmapping={}; p=0
 full_match=0; full_n=0; im=0; im_n=0; ncm=0; ncn=0; bgm=0; bgn=0; triad=[]
 for rc,tc in zip(ral,tal):
  if rc=='-': continue
  p+=1 # 1-based reference domain position
  upos=ref_start+p-1
  match=(tc==rc)
  full_n+=1; full_match+=match
  if upos in inter:
   im_n+=1; im+=match
  elif upos in range(ref_start,ref_end+1):
   bgn+=1; bgm+=match
  if upos in noncat:
   ncn+=1; ncm+=match
  if upos in cat: triad.append((upos,rc,tc))
 # nonzero interface denominator should always 37
 table=[[ncm,ncn-ncm],[bgm,bgn-bgm]]
 odds,p=fisher_exact(table,alternative='less')
 identity_triad=sum(rc==tc for _,rc,tc in triad)
 rows.append({'gene':name,'accession':acc,'domain_identity':full_match/full_n,'interface_identity':im/im_n,'noncat_interface_identity':ncm/ncn,'background_identity':bgm/bgn,'interface_n':im_n,'background_n':bgn,'noncat_interface_matches':ncm,'noncat_interface_n':ncn,'background_matches':bgm,'triad_matches':identity_triad,'triad':triad,'fisher_less_p':p})
for r in sorted(rows,key=lambda x:x['field'] if False else -x['interface_identity']):
 print(f"{r['gene']:5s} whole={r['domain_identity']:.3f} interface={r['interface_identity']:.3f} noncat={r['noncat_interface_identity']:.3f} bg={r['background_identity']:.3f} triad={r['triad_matches']}/3 p={r['fisher_less_p']:.4g}")
json.dump({'reference':ref_name,'interface_positions':sorted(inter),'catalytic_positions':sorted(cat),'rows':rows},open('/app/analysis/processed/protease_specificity.json','w'),indent=2)
