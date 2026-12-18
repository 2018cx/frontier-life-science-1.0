from pathlib import Path
import json,re,collections,math
import numpy as np,pandas as pd,gemmi
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
RAW=Path('/app/data/raw');DER=Path('/app/data/derived');DER.mkdir(exist_ok=True)
SEQ=''.join((RAW/'uniprot_P06280.fasta').read_text().splitlines()[1:])
def pos(a):return np.array([a.pos.x,a.pos.y,a.pos.z])
def distance(a,b):return float(np.linalg.norm(pos(a)-pos(b)))
def load(p):
 s=gemmi.read_structure(str(RAW/f'{p}.cif'));s.setup_entities();return s,s[0]
def chains_polymers(m):
 for ch in m:
  if any(r.entity_type.name=='Polymer' for r in ch):yield ch
def at(r,name):return r.find_atom(name,'*')
# Retrieve-to-seq explicitly checks PDB author coordinates not guessed from PDB present protein
ref_rec=SeqIO.read(RAW/'NM_000169.3.gb','genbank')
cds=[f for f in ref_rec.features if f.type=='CDS'][0]
assert cds.qualifiers['translation'][0]==SEQ
assert len(str(cds.extract(ref_rec.seq)))==1290
print('NM CDS translation exact match P06280 repr length',len(SEQ),'nt',len(str(cds.extract(ref_rec.seq))),flush=True)
# Scaffold exon/clinvar pipeline as-independent (no broad high-dimensional needed); map every records one record only
recs=[]
for b in json.loads((RAW/'clinvar_gla_esummary.json').read_text()):
 if 'result' not in b: continue
 for uid in b['result'].get('uids',[]):
  r=b['result'][uid]
  if any(g['symbol']=='GLA' and g['geneid']=='2717' for g in r['genes']):recs.append(r)
recs={r['uid']:r for r in recs};print('API unique GLA records',len(recs))
vrows=[]
for r in recs.values():
 if not r['variation_set']:continue
 v=r['variation_set'][0]
 loc=next((v1 for v1 in v.get('variation_loc',[]) if v1.get('assembly_name')=='GRCh38' and v1.get('status')=='current'),None)
 # multitranscript duplicated protein variations share accession for haplotype: restrict unique arugments but explicit report
 proteins=tuple(dict.fromkeys(x.strip() for x in r['protein_change'].split(',') if x.strip()))
 # practical counts based on curated clinical accession, projection kept once per protein change; start unique alleles map to SPDI
 genomic=(loc or {}).get('start')
 patterns=re.findall(r'NM_000169\.3\(GLA\):(c\.[^\)]+)',r['title'])
 h=patterns[0] if patterns else ''
 cp=re.search(r'(\d+)(?:_|$|del|dup|ins|inv|>|\[)',h)
 cdn=int(cp.group(1)) if cp else None
 base_means=sum('missense' in p for p in r['molecular_consequence_list'])
 vrows.append({'uid':r['uid'],'accession':r['accession'],'title':r['title'],'type':r['obj_type'],'classification':r['germline_classification']['description'],'review':r['germline_classification']['review_status'],'last_evaluation':r['germline_classification']['last_evaluated'],'molecular':';'.join(r['molecular_consequence_list']),'pchange_list':';'.join(proteins),'first_protein':proteins[0] if proteins else '','traits':';'.join(dict.fromkeys(t['trait_name'] for t in r['germline_classification']['trait_set'])),'hgvs_c':h,'canonical_cdn_start':cdn,'grch38_pos':genomic,'grch38_stop':(loc or {}).get('stop'),'spdi':v.get('canonical_spdi'),'genes':len(r['genes']),'nMeasures':len(r['variation_set'])})
vdf=pd.DataFrame(vrows);vdf.to_csv(DER/'ClinVar_GLA_unique_accessions.tsv',sep='\t',index=False)
plp=vdf[df.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']) if False else vdf.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
plp=plp.drop_duplicates('accession')
print('P/LP classifications accession counts',len(plp),plp.groupby(['classification','review']).size().to_dict())
print('P/LP in canonical Fabry disease',sum(plp.traits.str.contains('Fabry',case=False)),'case insensitive contains fabr',sum(plp.traits.str.contains('fabr',case=False)))
# whole coding HGVS matched vs reported start, correct semantics two directions biological. AA position from CDS direct only c located and mRNA CDS fixed start 23.
# Parse 3letter residue api with Bio IUPACData to one
from Bio.Data import IUPACData
for conversion in [IUPACData.protein_letters_3to1_extended]: pass
three_to_one=IUPACData.protein_letters_3to1_extended
def molecular_category(row):
 m=row.molecular.tolist() if False else str(row.molecular)
 if 'frameshift' in m:return 'frameshift'
 if 'initiator_codon' in m:return 'start loss'
 if 'nonsense' in str(row.first_protein) or str(row.first_protein).endswith('*'):return 'nonsense'
 if 'missense' in m:return 'missense'
 if 'inframe' in m:return 'in-frame indel'
 if 'splice' in m:return '(99fallback)' if False else 'splice'
 return str(list(row.type)) if False else str(row.type)
plp=plp.copy();plp['functional_category']=plp.apply(molecular_category,axis=1)
print('molecular category',plp.functional_category.value_counts().to_dict())
print('P/LP object category',plp.type.value_counts().to_dict())
patt=re.compile(r'([A-Z])(\d+)([A-Z*?])$')
miss_rows=[]
for _,row in vdf.iterrows():
 for pp in str(row.pchange_list).split(';'):
  mat=re.fullmatch(r'([A-Z])(\d+)([A-Z])',pp)
  if mat:
   posn=int(mat.group(2));ifpos=patt if False else None
   aa=str(globals().get('bio_one','')) if False else None
   x=dict(row);x.update({'pchange':pp,'ref':three_to_one.get(mat.group(1),mat.group(1)),'pos':posn,'alt':three_to_one.get(mat.group(3),mat.group(3))})
   if not 1<=posn<=len(SEQ):continue
   x['reference_mismatch']=(SEQ[posn-1]!=mat.group(1))
   if x['reference_mismatch']:continue
   miss_rows.append(x)
miss=pd.DataFrame(miss_rows).drop_duplicates(['accession','pchange'])
print('missense ref mismatch',miss.reference_mismatch.sum())
print('missense P/LP',sum(miss.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])),'positions',miss[miss.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])].pos.nunique())
misplp=miss[miss.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
misnon=miss[~miss.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
print('missense non PLP VUS/conflicts/B/LB',len(misnon),'positions',misnon.pos.nunique())
# 45 large out-of-coding predictions CNV have no current GRCH38; directly report not appropriate out-coded general.
print('P/LP reviews',plp.review.value_counts().to_dict())
print('Truncating map mature span P/LP',pd.crosstab(plp.functional_category,pd.cut(plp.canonical_cdn_start,[0,93,1290],include_lowest=True)).to_dict())
# Primary provenance counts from databases not conclusions of effect; overlap special HGVS haplotypes each full secondary p mapped too pdup.
# from sequence PDB to GLAT full sequence, raw structures see report expected mature 32..421 not 429 most truncated construct.
pmap={};st,m=load('3S5Y')
for ch in ['A','B']:
 for r in m[ch]:
  if r.entity_type.name=='Polymer':pmap[(ch,int(r.seqid.num))]=r.name
misplp_struct=[(p,misplp[misplp.pos==p].pchange.nunique()) for p in pmap.values() if False]
print('Missense observed positions',sum(bool(set([r.seqid.num for r in m['A'] if r.entity_type.name=='Polymer'])&set(misplp.pos)) for _ in [0]),'present fold',len(set([r.seqid.num for r in m['A'] if r.entity_type.name=='Polymer'])&set(misplp.pos)))
# catalog wrong-source associations allowable variants clinically refer GLA not gene-only incidental broad overlap.
# direct stop evidence positive sequence constraints not qPCR mechanistic
plp[['accession','title','type','functional_category','classification','review','grch38_pos','spdi']].to_csv(DER/'GLA_PLP_records.tsv', sep='\t', index=False)
misplp[['accession','title','classification','review','ref','pos','alt','grch38_pos','traits','spdi']].to_csv(DER/'ClinVar_GLA_PLP_missense.tsv',sep='\t',index=False)
miss.to_csv(DER/'ClinVar_GLA_missense_all.tsv',sep='\t',index=False)
misnon[['accession','title','classification','ref','pos','alt','grch38_pos']].to_csv(DER/'ClinVar_GLA_other_missense.tsv',sep='\t',index=False)
## Structural measurements
contacts=[];contacts_burial=[];refs=[]
for ch in m:
 for r in ch:
  if r.name!='DGJ':continue
  ligand=f'{ch.name}{r.seqid.num}'
  heavy=[a for a in r if a.element.name in ['C','N','O'] and a.altloc in ['\x00',' ','A']]
  for la in heavy:
   for pch in m:
    for pr in pch:
     if pr.entity_type.name!='Polymer':continue
     for pa in pr:
      if pa.element.name in ['H'] or pa.altloc not in ['\x00',' ','A']:continue
      d=distance(la,pa)
      if d<=5.0:contacts.append({'ligand':ligand,'lig_atom':la.name,'lig_el':la.element.name,'protein_chain':pch.name,'residue':pr.name,'position':pr.seqid.num,'protein_atom':pa.name,'distance':d})
  pocket=[]
  for pr in m[ch.name]:
   if pr.entity_type.name!='Polymer':continue
   ds=[distance(la,a) for la in heavy for a in pr if a.element.name!='H' and a.altloc in ['\x00',' ','A']]
   if ds and min(ds)<=5.0:pocket.append((pr.name,int(pr.seqid.num),min(ds)))
  print(ligand,'heavy atoms',len(heavy),'pocket<=5',pocket,flush=True)
  contacts_burial.append({'ligand':ligand,'n_heavy':len(heavy),'occupancy':','.join(str(x.occ) for x in heavy),'B_mean':np.mean([x.b_iso for x in heavy])})
pd.DataFrame(contacts).to_csv(DER/'GLA_DGJ_contacts_le5_0A.tsv',sep='\t',index=False)
pd.DataFrame(contacts_burial).to_csv(DER/'GLA_DGJ_occupancy.tsv',sep='\t',index=False)
ct=pd.DataFrame(contacts);same=ct[ct.ligand.str[0]==ct.protein_chain]
polar=same[(same.distance<=3.5)&(same.lig_el.isin(["N","O"]))&(same.protein_atom.str.startswith(("N","O")))]
print('Polar contacts',polar.to_string(index=False));
polar.to_csv(DER/'GLA_DGJ_short_polar_contacts.tsv',sep='\t',index=False)
pocketset=sorted(same[same.distance<=5].position.unique());print('pocket set',pocketset)
short=sorted(polar.position.unique());print('short polar residues',short)
pockstats=[]
for p in pocketset:
 ppha=misplp[misplp.pos==p]; non=misnon[misnon.pos==p]
 pockstats.append({'pocket_at_5A':p,'unique_PLP_protein_changes':ppha.pchange.nunique() if len(ppha) else 0,'unique_other_changes':non.pchange.nunique() if len(non) else 0,'PLP': ppha.accession.tolist(),'other':non.accession.tolist() if len(non) else []})
pd.DataFrame(pockstats).to_csv(DER/'GLA_pocket_variant_map.tsv',sep='\t',index=False)
print('missense at measured 5A site',pockstats)
# full atomic contact maps in ebook not residue contact name swapped
# C-alpha superpositions using Gemmi transformations from one structure onto prior; record both are same coords as expected.
def cas(pdb, chain):
 _,mm=load(pdb);out={}
 for r in mm[chain]:
  if r.entity_type.name=='Polymer':
   a=at(r,'CA')
   if a:out[int(r.seqid.num)]=pos(a)
 return out
comp=[]
alllocal={}
for q,ch in [('3GXN','A'),('3GXN','B'),('1R46','A'),('1R46','B')]:
 a=cas('3S5Y',ch); b=cas(q,ch); sites=sorted(set(a)&set(b));p1=[gemmi.Position(*a[n]) for n in sites];p2=[gemmi.Position(*b[n]) for n in sites]
 sup=gemmi.superpose_positions(p1,p2)
 shifts=np.array([(sup.transform.apply(p2[i])-p1[i]).length() for i in range(len(sites))])
 row={'comparison':q,'bound_chain':ch,'n_CA':len(sites),'global_CA_RMSD':sup.rmsd,'emergent_shift_max':shifts.max(),'emergent_shift_site':sites[int(shifts.argmax())]};print(row,flush=True)
 dif=pd.DataFrame({'position':sites,'Cα_shift':shifts,'pocket_at_5A':np.isin(sites,pocketset)});dif.to_csv(DER/f'{ch}_3S5Y_vs_{q}_CA_shifts.csv',index=False)
 row['pocket_RMSD']=float(np.sqrt(np.mean(shifts[dif.pocket_at_5A]**2)));row['nonpocket_RMSD']=float(np.sqrt(np.mean(shifts[~dif.pocket_at_5A]**2)));print('local groups',row['pocket_RMSD'],row['nonpocket_RMSD'])
 comp.append(row)
json.dump(comp,(DER/'GLA_bound_vs_apo_Cα_RMSD.json').open('w'),indent=2)
## 3S5Y electron density: whether ligand atomic centers stand in observed map, direct grid values; not map sigma canonical.
mapp=gemmi.read_ccp4_map(str(RAW/'3S5Y.ccp4'),setup=True);grid=mapp.grid
dens=[]
for ch in m:
 for r in ch:
  if r.name=='DGJ':
   for a in r:
    if a.element.name in ['C','N','O']:dens.append({'class':f'DGJ_{ch.name}','residue':f'{ch.name}{r.seqid.num}','atom':a.name,'rho':grid.interpolate_value(a.pos,1),'occ':a.occ})
    if a.element.name=='H':raise RuntimeError('unexpected explicit H')
# matched protein CA at r32..421 for chain A and B; "density range protein not sample carrier"
for ch in ['A','B']:
 for r in m[ch]:
  if r.entity_type.name=='Polymer':
   a=at(r,'CA')
   if a:dens.append({'class':f'protein_CA_{ch}','residue':f'{r.name}{r.seqid.num}','atom':'CA','rho':grid.interpolate_value(a.pos,1),'occ':a.occ})
g=np.array(grid).astype(float);gs=g.std();print('gridN',g.size,'mean',g.mean(),'std',gs,'minmax',g.min(),g.max())
dens=pd.DataFrame(dens);dens['grid_SD_z_not_standard_map_sigma']=(dens.rho-g.mean())/gs
dens.to_csv(DER/'GLA_3S5Y_electron_density_sample.csv',index=False)
print('density summaries',dens.groupby('class').rho.describe().to_string(),flush=True)
pd.DataFrame(comp).to_csv(DER/'GLA_Calpha_comparisons.csv',index=False)
## nearest human similarly folded glycosidase sequence and selectivity control actual bound case
naga=''.join(s for s in (RAW/'uniprot_P17050.fasta').read_text().splitlines()[1:]);galc=''.join(s for s in (RAW/'uniprot_P54803.fasta').read_text().splitlines()[1:])
for acc,sq in [('P17050_NAGA',naga),('P54803_GALC',galc),('P06278_GLA',SEQ),('P10253_GAA',''.join((RAW/'uniprot_P10253.fasta').read_text().splitlines()[1:]))]:
 al=PairwiseAligner();al.mode='global';al.match_score=1;al.mismatch_score=-1;al.open_gap_score=-4;al.extend_gap_score=-1
 aln=al.align(SEQ,sq)[0]
 print('identity ',acc,'aligned columns',len(str(aln).splitlines()[0]),'raw identity matches',sum(x==y for x,y in zip(str(aln).splitlines()[0],str(aln).splitlines()[2])),'score',aln.score)
 (DER/f'pairwise_{acc}.txt').write_text(str(aln))
for p in ['3S5Y','3GXT','3S5Z','3HG2','3HG3','3HG4','3HG5','4DO4','4DO5','4DO6','3H53','3H54','3H55','3IGU']:
 _,mm=load(p)
 lig=[(ch.name,r.name,int(r.seqid.num),len(r)) for ch in mm for r in ch if r.name in ['DGJ','NOJ']]
 print('entity ligand search',p,lig)
# the closest human struct known by cross reference, (brief P17050->bound not use actual same as GLA model)
bound='4DO5'
# align sequences to apo4DO5 vs bound do5 data identifi-position plus homolog positions, not GLA numbering
ll=[]
for p in ['4DO4','4DO5','4DO6']:
 st,mo=load(p);prot={}
 for ch in ['A','B']:
  ca=[]
  for r in mo[ch]:
   if r.entity_type.name=='Polymer':
    a=at(r,'CA')
    if a:prot.setdefault(ch,{})[int(r.seqid.num)]=pos(a)
  ll.append((p,ch,prot.get(ch,{})))
for p,ch,l in ll:
 nrms=[]
 for q,c,l2 in ll:
  if p==q and ch==c:continue
  sites=sorted(set(l)&set(l2));p1=[gemmi.Position(*l[n]) for n in sites];p2=[gemmi.Position(*l2[n]) for n in sites]
  if len(sites)<100:continue
  sp=gemmi.superpose_positions(p1,p2);row={'db1':p,'db2':q,'chains':ch+'-'+c,'n':len(sites),'rmsd':sp.rmsd};nrms.append(row)
 pd.DataFrame(nrms).to_csv(DER/f'NAGA_structure_all_pairwise_{p}_{ch}.csv',index=False)
 print('NAGA',p,ch,nrms)
print('INTERPRETATION DRAGON COMMAND DONE',flush=True)
