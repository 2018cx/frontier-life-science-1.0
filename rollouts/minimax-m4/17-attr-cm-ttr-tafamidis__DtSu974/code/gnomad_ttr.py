import json,re,pandas as pd,numpy as np
for ds in ['gnomad_r4','gnomad_r3','gnomad_r2_1']:
 d=json.load(open(f'/app/data/raw/gnomad_ttr_{ds}.json'))['data']['gene']; rows=[]
 for x in d['variants']:
  t=x.get('transcript_consequence') or {}
  h=t.get('hgvsp'); c=t.get('major_consequence')
  if not h or c not in ('missense_variant','inframe_insertion','inframe_deletion','frameshift_variant','stop_gained','start_lost','splice_acceptor_variant','splice_donor_variant'): continue
  m=re.search(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})',h)
  # one-letter conversion
  aa3={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
  pc=None; pos=None; wt=None; mut=None
  if m:
   wt=aa3.get(m.group(1)); mut=aa3.get(m.group(3)); pos=int(m.group(2)); pc=(wt+str(pos)+mut) if wt and mut else None
  ex=x.get('exome') or {}; ge=x.get('genome') or {}; jo=x.get('joint') or {}
  rows.append({'dataset':ds,'variant_id':x['variant_id'],'pos':x['pos'],'ref':x['ref'],'alt':x['alt'],'rsids':';'.join(x.get('rsids') or []),'consequence':c,'hgvsc':t.get('hgvsc'),'hgvsp':h,'protein_change':pc,'precursor_pos':pos,'mature_pos':pos-20 if pos is not None else np.nan,'exome_ac':ex.get('ac'),'exome_an':ex.get('an'),'exome_af':ex.get('af'),'genome_ac':ge.get('ac'),'genome_an':ge.get('an'),'genome_af':ge.get('af'),'joint_ac':jo.get('ac'),'joint_an':jo.get('an'),'filters':';'.join((ex.get('filters') or [])+(ge.get('filters') or []))})
 df=pd.DataFrame(rows); df.to_csv(f'/app/analysis/tables/gnomad_ttr_{ds}_protein_variants.tsv',sep='\t',index=False)
 print('\n',ds,len(df),df.consequence.value_counts().to_dict()); print(df.head(10).to_string(index=False))
