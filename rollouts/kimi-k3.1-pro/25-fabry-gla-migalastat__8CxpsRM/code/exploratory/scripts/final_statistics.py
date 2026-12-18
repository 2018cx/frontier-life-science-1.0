from pathlib import Path
import json, re, math
import numpy as np,pandas as pd,gemmi
RAW=Path('/app/data/raw');DER=Path('/app/data/derived')
v=pd.read_csv(DER/'ClinVar_GLA_unique_accessions.tsv',sep='\t').drop_duplicates('accession')
plp=v[v.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
small=v[df.type!='Haplotype'] if False else v[~v.type.isin(['copy number gain','copy number loss','Complex','Haplotype'])]
print('all records: selected GLA GLN n',len(v),'P/LP',len(plp),'small no CNV/Complex/haplo',len(small),'P/LP small',sum(small.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])))
def simple(row):
 name=row.title
 
 category='nonsense' if str(row.first_protein).endswith('*') else ('frameshift' if str(row.first_protein).endswith('fs') else ('missense' if 'missense' in str(row.molecular) else ('in_frame_indel' if 'inframe' in str(row.molecular) else row.type)))
 return category
small=small.copy();small['simple_molecular']=small.apply(simple,axis=1)
print('simple P/LP distinct molecular',small[small.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])].simple_molecular.value_counts().to_dict())
miss=pd.read_csv(DER/'ClinVar_GLA_missense_all.tsv',sep='\t')
plpmiss=miss[miss.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
print('map exact P06280 missense',len(plpmiss),'sites',plpmiss.pos.nunique(),'ALLBUTVUS/pop',miss.classification.value_counts().to_dict())
# canonical transcript metrics seven exons contours assign cds numbers from exact NM fields, no ambiguous Ensembl metadata
hgvs=[]
for _,row in v.iterrows():
 m=re.search(r'NM_000169\.3\(GLA\):c\.(\d+)',row.title)
 cp=int(m.group(1)) if m else np.nan
 #149? exact CDS region by exon boundaries from NM_000169.3: exon1 1-216 etc in PreConcOx.
 ex=None
 if cp>0:
  cdsn=cp
  if cdsn<=195:ex=1
  elif cdsn<=369:ex=2
  elif cdsn<=547:ex=3
  elif cdsn<=639:ex=4
  elif cdsn<=801:ex=5
  elif cdsn<=999:ex=6
  elif cdsn<=1289:ex=7
  else:ex='outside coding'
  hgvs.append((cp,ex,int((cp+2)//3)))
 else:hgvs.append((np.nan,None,np.nan))
v[['NM_cds_start','NM_exon','aa_proper_start']]=hgvs
v.to_csv(DER/'ClinVar_GLA_coordinate_validated_unique.tsv',sep='\t',index=False)
print('NM first observed CDS parsed P/LP by exon',v[(v.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']))&v.NM_exon.notna()].groupby('NM_exon').size().to_dict())
print('prevent false complex count object',v[v.type=='Complex'][['accession','title','grch38_pos','spdi']].to_string(index=False))
# polys: active catalytic plus ligand ring, geometric model limits H not present general donor assignment based sidechains and backbone
pol=pd.read_csv(DER/'GLA_DGJ_short_polar_contacts.tsv',sep='\t')
print('polar by unique pattern',pol.nunique().to_dict())
print('no explicit H, qualification polar contact geometry only all columns',pol.columns.tolist())
print('ligand mean heavy contacts',pol.groupby(['ligand'])['distance'].agg(['min','mean','max']).to_string())
# Solvent models computed by standard Biopython ShrakeRupley directly loaded original mmCIF chain A only, no CROSS needed.
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import ShrakeRupley
bp=MMCIFParser(QUIET=True).get_structure('glaa',RAW/'3S5Y.cif');sr=ShrakeRupley();sr.compute(bp,level='R')
sasa=[]
maxs={'ALA':106,'ARG':248,'ASN':157,'ASP':163,'CYS':135,'GLN':198,'GLU':194,'GLY':85,'HIS':184,'ILE':169,'LEU':183,'LYS':205,'MET':188,'PHE':224,'PRO':151,'SER':140,'THR':172,'TRP':258,'TYR':229,'VAL':162}
for r in bp[0]['A']:
 if r.id[0]!=' ' or r.resname not in maxs:continue
 p=r.id[1]; sasa.append({'position':p,'residue':r.resname,'SASA_all3ASY':r.sasa,'relative_to_max_reference':r.sasa/maxs[r.resname],'PLP_count_distinct':len(plpmiss[plpmiss.pos==p]),'other_count_distinct':len(miss[(~miss.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']))&(miss.pos==p)])})
ss=pd.DataFrame(sasa);ss.to_csv(DER/'GLA_chainA_ASU_SASA_authors.csv',index=False)
print('SASA categories counts',pd.cut(ss.relative_to_max_reference,[-1,.2,.5,2]).value_counts().to_dict())
print('P/LP distributed',pd.crosstab(pd.cut(ss.relative_to_max_reference,[-1,.2,.5,2]),ss.PLP_count_distinct>0))
print('contact distances',pol.groupby(['ligand']).distance.agg(['min','mean','max']).to_string())
print('density direct ligand CA direct summary',pd.read_csv(DER/'GLA_3S5Y_electron_density_sample.csv').groupby('class').rho.agg(['min','mean','max']).to_string())
print('apo/bound same residue CPU',pd.read_csv(DER/'GLA_Calpha_comparisons.csv').to_string(index=False))
n=collections if False else None
