from pathlib import Path
import gemmi,numpy as np,pandas as pd,json
from Bio import SeqIO,Align
from Bio.Align import PairwiseAligner
RAW=Path('/app/data/raw');DER=Path('/app/data/derived')
q=str(next(SeqIO.parse(RAW/'uniprot_P06280.fasta','fasta')).seq);t=str(next(SeqIO.parse(RAW/'uniprot_P17050.fasta','fasta')).seq)
a=PairwiseAligner(substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),mode='global',open_gap_score=-11,end_gap_score=-1).align(q,t)[0]
pairs=[(int(a.indices[0,i]),int(a.indices[1,i])) for i in range(a.indices.shape[1]) if a.indices[0,i]>=0 and a.indices[1,i]>=0 and a.indices[0,i]<len(q) and a.indices[1,i]<len(t)]
ident=[(i,j) for i,j in pairs if q[i]==t[j]]
print('GLA NAGA identity',len(ident),len(pairs),ident and len(ident)/len(pairs), 'residuemap_D170_D231',[(i+1,j+1,q[i],t[j]) for i,j in pairs if q[i]=='D' and i+1 in [47,170,231,203,227,92,93]])
(DER/'GLA_NAGA_alignment.txt').write_text(str(a))
for p in ['3S5Y','3TV8','4DO5','3GXN','3HG2','3GXT']:
 s=gemmi.read_structure(str(RAW/f'{p}.cif'));s.setup_entities();m=s[0]
 print(p,'resolution',gemmi.cif.read(str(RAW/f'{p}.cif')).sole_block().find_value('_refine.ls_d_res_high'))
# all atom distances and conform RMS without offset model misattribution
# decrease all categorical H assignment invalid remote neighbor classification
for p in ['3S5Y','3TV8']:
 st=gemmi.read_structure(str(RAW/f'{p}.cif'));st.setup_entities();m=st[0]
 r=[r for r in m['A'] if r.name=='ASP' and r.seqid.num==170][0];print(p,'Asp170 present',[(a.name,a.altloc,a.occ) for a in r])
# HGVS nonsense/fs Deduplicated small variants blazing 1 one record no repeats: raw gextract names may offender fallback unknown noattribute
d=pd.read_csv(DER/'ClinVar_GLA_unique_accessions.tsv',sep='\t').drop_duplicates('accession');pl=d[d.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
ren=[]
for _,r in pl.iterrows():
 m='missense' in str(r.molecular);n=str(r.first_protein).endswith('*');fs='frameshift' in str(r.molecular) or str(r.first_protein).endswith('fs');cnv=r.type in ['copy number gain','copy number loss'];
 category='CNV' if cnv else ('truncating' if n or fs else ('missense' if m else ('inframe indel' if 'inframe' in str(r.molecular) else 'splice/other')))
 aa=int((r.canonical_cdn_start+2)//3) if pd.notna(r.canonical_cdn_start) else None
 ren.append({'accession':r.accession,'title':r.title,'type':r.type,'category':category,'aa':aa,'exon':int(r.NM_exon) if hasattr(r,'NM_exon') else None})
print('P_LP truncating',sum(x['category']=='truncating' for x in ren),'missense',sum(x['category']=='missense' for x in ren),'splice/other',sum(x['category']=='splice/other' for x in ren),'CNV',sum(x['category']=='CNV' for x in ren))
print('truncating in signal/propeptide <=31',sum(x['category']=='truncating' and x['aa'] and x['aa']<=31 for x in ren),'in mature 32..429',sum(x['category']=='truncating' and x['aa'] and x['aa']>=32 and x['aa']<=429 for x in ren))
# not strong statement CNV both gain/loss likely nonspecific diagnosis use purging CNV extraction
print('CLINVAR FAMILY RESULTS prior were descriptive classification not Mendelian',flush=True)
print('P_LP review status',pl.review.value_counts().to_dict())
print('CNV skip these, noisy as independent GLA cause',pl[pl.type.isin(['copy number gain','copy number loss'])].size)
# variant distribution exact mutations same P/LP less read biased comparison regions MAF excluded caution cohort
s=pd.read_csv(DER/'GLA_pathogenic_site_monomerSASA.tsv',sep='\t');print('reported P_LPsolvent',s[s.PLP_variants>0].groupby(pd.cut(s.ratio_reference_ASA,[-1,.2,.5,2])).size().to_dict())
print('P_LPsites direct 5A contact',len(pd.read_csv(DER/'GLA_pocket_variant_map.tsv')))
# Data not never requested all values rendered direct log strings only
