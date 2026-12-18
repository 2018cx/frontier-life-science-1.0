from pathlib import Path
import json,collections,json as js
import pandas as pd,numpy as np,gemmi
R=Path('/app'); RAW=R/'data/raw';DER=R/'data/derived'
# all reasonable SNV exact matching in both data sets; keep misses against source less data in AN.na; robust completeness ratios in matched & unobserved
ss=pd.read_csv(DER/'ClinVar_GLA_unique_accessions.tsv',sep='\t').drop_duplicates('accession')
ss=ss[ss.type.isin(['single nucleotide variant','Deletion','Duplication','Indel','Insertion','Microsatellite'])&ss.spdi.notna()]
pop=[]
for source in ['genomes','exomes']:
 m=pd.read_csv(DER/f'GLA_gnomAD_{source}_P_L_control.tsv',sep='\t')
 n=pd.read_csv(DER/f'GLA_gnomAD_{source}_not_PLP_control.tsv',sep='\t')
 d=pd.concat([m,n]).sort_values('accession',ascending=True)
 # all records complete? currently not matching excluded see up fraction
 for mode,ex in [('P_L',d.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])),('nonP',d.classification.isin(['Uncertain significance','Conflicting classifications of pathogenicity','Benign','Likely benign']))]:
  x=d[ex&(d.matched if False else d.AC>=0)]
  x['AN']=pd.to_numeric(x.AN,errors='coerce')
  print(source,mode,'in files',len(x),'positiveAC',sum(x.AC>0),'proportion_observed_ClinVar_rare',len(x),'AN positive',sum(x.AN>0),'AF>1e4',sum(x.AF>1e-4))
# mis/evidence curate correct PDB pocket other never P implied critique public dataone
miss=pd.read_csv(DER/'ClinVar_GLA_missense_all.tsv',sep='\t')
plm=miss[miss.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
print('missense row source accession unique',plm.accession.nunique(),'distinct (site,ref,alt)',plm[['pos','ref','alt']].drop_duplicates().shape)
# P/LP other accessions shared haplotypes; gene_variant counts reports right side
print('site all=',plm.pos.nunique(),'mature32-429',len(plm[(plm.pos>=32)&(plm.pos<=429)]),'site',plm[(plm.pos>=32)&(plm.pos<=429)].pos.nunique(),'signal peps <=31',plm[plm.pos<32].pos.nunique())
pol=pd.read_csv(DER/'GLA_DGJ_short_polar_contacts.tsv',sep='\t');cp=pol[pol.ligand.str[0]=='A'];pocket=set(pol.position.tolist())
print('Direct 5A P/LP coverage distinct normalized substitutions',len(plm[plm.pos.isin([47,92,93,134,142,168,170,203,206,207,227,231,266,267])]),'sites',plm[plm.pos.isin([47,92,93,134,142,168,170,203,206,207,227,231,266,267])].pos.nunique())
# sidechain all atom RMS known take superpose glob search before no candidates backbones simple precise atom names
def load(p,ch='A'):
 st=gemmi.read_structure(str(RAW/f'{p}.cif'));st.setup_entities();m=st[0]
 res={}
 for r in m[ch]:
  if r.entity_type.name=='Polymer':res[int(r.seqid.num)]=r
 return res
def coords(b,x):
 ca=np.array([r.find_atom('CA','*').pos for r in b.values()])
 ca= np.array([[a.x,a.y,a.z] for a in ca])
 return ca
cent=[]
ref=load('3S5Y');defpos={n:[r.find_atom('CA','*').pos for r in x.values()] if False else None for n,x in []}
# residue shift table key CA CB OD1 pair expected catalytic raw all cis-trans crystal intentionally
for other in ['3GXN','3HG2','3TV8','3S5Y','3GXT']:
 b=load(other);sites=sorted(set(ref)&set(b));p1=[ref[i].find_atom('CA','*').pos for i in sites];p2=[b[i].find_atom('CA','*').pos for i in sites];sp=gemmi.superpose_positions(p1,p2)
 print('global_rmsd',other,sp.rmsd,'common',len(sites))
 for resid in [92,93,134,170,203,231]:
  if resid not in ref or resid not in b:continue
  d=[]
  for atom in ['CA','CB','OD1','OD2']:
   aa=ref[resid].find_atom(atom,'*');bb=b[resid].find_atom(atom,'*')
   if not aa or not bb:continue
   sh=(sp.transform.apply(bb.pos)-aa.pos).length();d.append((atom,sh))
  print('Conformation',other,resid,d)
# Only wild-type apo comparisons allow an Asp170 ligand-induced interpretation; 3TV8 is D170A.
# Density second replication values present caveat occupancy priors other densities use .cpp4 ion diff sigma
# categories synthevalid focused loc called other intentionally not series手里的
vr=pd.DataFrame(js.load(open(DER/'GLA_bound_vs_apo_Cα_RMSD.json')))
print(vr.to_string(index=False))
# no ambiguous c-terminal GLA bound basis 3S5Y author numbering multiples
# Attributes downloaded generated sources hash done
import hashlib
for p in ['uniprot_P06280.fasta','NM_000169.3.gb','pubchem_migalastat.sdf','DGJ_ideal.sdf','clinvar_gla_esummary.json','3S5Y.cif','3TV8.cif','4DO5.cif','3GXN.cif','3HG2.cif','3S5Y.ccp4','3TV8.ccp4']:
 print('sha256',p,hashlib.sha256((RAW/p).read_bytes()).hexdigest())
