from pathlib import Path
import json,re,collections,math
import pandas as pd,numpy as np
ROOT=Path('/app');RAW=ROOT/'data/raw';DER=ROOT/'data/derived'
seq=''.join((RAW/'uniprot_P06280.fasta').read_text().splitlines()[1:])
recs=[]
for b in json.loads((RAW/'clinvar_gla_esummary.json').read_text()):
 if 'result' not in b:continue
 for uid in b['result'].get('uids',[]):
  r=b['result'][uid]
  if any(g['symbol']=='GLA' and g['geneid']=='2717' for g in r['genes']):recs.append(r)
print('records returned with GLA gene 2717',len(recs))
print('aggregate classifications',collections.Counter(r['germline_classification']['description'] for r in recs))
print('object types',collections.Counter(r['obj_type'] for r in recs))
print('review statuses',collections.Counter(r['germline_classification']['review_status'] for r in recs))
records=[]
for r in recs:
 g={k:gname for k,gname in r.items() if False}
 if not r['variation_set']:continue
 v=r['variation_set'][0]; loc=[v1 for v1 in v.get('variation_loc',[]) if v1.get('assembly_name')=='GRCh38' and v1.get('status')=='current']
 if not loc:loc=[v1 for v1 in v.get('variation_loc',[]) if v1.get('assembly_name')=='GRCh38']
 traits=r['germline_classification']['trait_set']
 trait=list(set(t['trait_name'] for t in traits))
 pchanges=[x.strip() for x in r['protein_change'].split(',') if x.strip()]
 pchanges=list(dict.fromkeys(pchanges))
 for pchange in pchanges:
  mm=re.fullmatch(r'([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})',pchange) if False else re.fullmatch(r'([A-Z])(\d+)([A-Z])',pchange)
  pos=int(mm.group(2)) if mm else 0
  loc0=loc[0] if loc else {}
  records.append({'uid':r['uid'],'accession':r['accession'],'title':r['title'],'type':r['obj_type'],'protein':pchange,'ref':mm.group(1) if mm else '','position':pos,'alt':mm.group(3) if mm else '','classification':r['germline_classification']['description'],'review':r['germline_classification']['review_status'],'date':r['germline_classification']['last_evaluated'],'molecular':';'.join(r['molecular_consequence_list']),'chromosome':'X','start':loc0.get('start'),'stop':loc0.get('stop'),'spdi':v.get('canonical_spdi'),'traits':';'.join(trait)})
df=pd.DataFrame(records)
# parse non pathogenic as match comparators all small records (exclude weak Origin no flag in summary)
miss=df[(df.ref!='')&(df.position>=1)&(df.alt!='*')]
print('all computed molecular consequences',collections.Counter(df.molecular).most_common(20))
print('protein-change parsed',len(miss),'distinct site',miss.position.nunique(),'bad site',miss[~miss.position.isin(range(1,len(seq)+1))])
df.to_csv(DER/'ClinVar_GLA_germline_localized.tsv',sep='\t',index=False)
plp=miss[miss.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
non=miss[miss.classification.isin(['Uncertain significance','Conflicting classifications of pathogenicity','Likely benign','Benign'])]
print('P/LP missense substitutions',len(plp),'unique',plp[['accession','protein']].drop_duplicates().shape[0],'positions',plp.position.nunique())
print('non-P missense substitutions',len(non),'positions',non.position.nunique())
print('Fabry annotations P/LP',collections.Counter(t for row in plp.traits for t in row.split(';') if 'fabr' in t.lower()).most_common())
# classify frameshift nonsense and selected consequence cases
plpdf=df[df.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
for cat,mask in [('nonsense',plpdf.protein.str.endswith('*')|plpdf.molecular.str.contains('nonsense')|plpdf.protein.str.contains(r'\*$',regex=True)),('frameshift',plpdf.molecular.str.contains('frameshift')),('splice',plpdf.molecular.str.contains('splice')),('inframe_indel',plpdf.molecular.str.contains('inframe')),('large_CNV_gain',plpdf.type.eq('copy number gain')),('large_CNV_loss',plpdf.type.eq('copy number loss'))]:
 print('protein evidence class',cat,int(mask.sum()),'unique accessions',plpdf.loc[mask,'accession'].nunique())
print('pathogenic class count has duplicate consequence projections, total reports',len(plpdf),'unique records',plpdf.accession.nunique())
# Ensembl canonicalcoding/exon metadata from primary API, not a precomputed answer
canonical=json.loads((RAW/'ensembl_GLA_canonical_transcript.json').read_text())
trans=canonical['Translation']
ncode=[];genomic_to_cds={};exon_cds={}
for ex in sorted(canonical['Exon'],key=lambda x:x['start'],reverse=True):
 positions=range(min(ex['end'],trans['end']),max(ex['start'],trans['start']),-1)
 for pos in positions:
  ncode.append(pos);genomic_to_cds[pos]=len(ncode)
 exon_cds[ex['id']]=(ncode.index(min(ex['end'],trans['end']))+1 if min(ex['end'],trans['end']) in ncode else None,len(ncode))
print('validated CDS positions',len(ncode),'genomic range',trans['start'],trans['end'])
assert len(ncode)==1287
# above translation start last residue includes terminal stop of1290; canonical full cds sequence still available from separate records
pos_exon=[]
for _,row in df.iterrows():
 ex=None;coding=None;aa=None
 if pd.notna(row.start) and int(row.start) in genomic_to_cds:
  coding=genomic_to_cds[int(row.start)]
  aa=int((coding-1)//3+1)
  ex=next((str(i) for i,e in enumerate(sorted(canonical['Exon'],key=lambda x:x['start'],reverse=True),1) if int(e['start'])<=int(row.start)<=int(e['end'])),None)
 pos_exon += [(ex,coding,aa)]
df['canonical_exon']=[e[0] for e in pos_exon];df['canonical_cds_pos']=[e[1] for e in pos_exon];df['cds_protein_start']=[e[2] for e in pos_exon]
print('HGVS protein vs CDS coordinate agree',sum((p>0)&(p==c) for p,c in zip(df.position,df.cds_protein_start)),'of uppercase-p parsed',len(df[df.position>0]))
df.to_csv(DER/'ClinVar_GLA_annotations.tsv',sep='\t',index=False)
print('plot exons field [7 canonical exons]',[(x,collections.Counter(x)) for x in ['canonical_exon']]); print('missense P/LP by canonical exon',plpdf[plpdf.position>0].groupby('canonical_exon').accession.nunique().to_dict())
# exact first-coordinate protein site corroboration; missing CNV not assigned to residues
# all unique parsed protein sites within fold
sites=sorted(set(plp.position));print('mature (32-429) P/LP sites',len([p for p in sites if 32<=p<=429]),'of',429-32+1,'propeptide sites',len([p for p in sites if p<32]))
print('density all pathogenic mapped bins',plp.groupby(pd.cut(plp.position, [0,31,84,126,164,226,269,322,429])).accession.nunique().to_dict())
# every site full ref/alt and accessions
print('top recurrent missense','\n',plp.groupby(['position','protein']).size().sort_values(ascending=False).head(20).to_string())
# hard limits non-whead retrained approximate classification; two-sample site Poisson appropriate compare distribution
from scipy.stats import fisher_exact,chi2_contingency
Pl=len(plp);Nl=len(non);Ps=plp.position.nunique();Ns=non.position.nunique()
print('site enrichment simple two independent sample','missense record path ratio',Pl/Nl,'position dedup path ratio',Ps/Ns,'records',Pl,Nl)
pocket_sites={47,92,93,134,142,143,168,170,203,206,207,227,231,266,267}
print('pocket PLP',plp[plp.position.isin(pocket_sites)].to_csv(index=False))
print('pocket nonPLP',non[non.position.isin(pocket_sites)].to_csv(index=False))
print('pocket occupancy PLP positions',plp[plp.position.isin(pocket_sites)].position.nunique(),'of',len(pocket_sites),'subset residues',len(pocket_sites))
print('pocket fraction nonp',non.position.isin(pocket_sites).mean(),'plp',plp.position.isin(pocket_sites).mean())
obs=[[int(plp.position.isin(pocket_sites).sum()),int((~plp.position.isin(pocket_sites)).sum())],[int(non.position.isin(pocket_sites).sum()),int((~non.position.isin(pocket_sites)).sum())]]
print('pocket odds fisher',obs,fisher_exact(obs))
plppath=plp[plp.traits.str.contains('Fabry',case=False)]
print('Fabry-associated parsed sites',len(plppath),plppath.position.nunique(),plppath.to_string(index=False).splitlines()[:4])
# coincidence with core structure sites and missing motif intuitions supplementary no causal inference promotion
