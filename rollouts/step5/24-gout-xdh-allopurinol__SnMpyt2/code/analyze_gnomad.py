import json,csv,re,collections
j=json.load(open('/app/analysis/gnomad_XDH_response.json'))
vs=j['data']['gene']['variants']
rows=[]
for v in vs:
 tc=v.get('transcript_consequence') or {}
 joint=v.get('joint') or {}; ex=v.get('exome') or {}; gen=v.get('genome') or {}
 rows.append({'variant_id':v['variant_id'],'chrom':v['chrom'],'pos':v['pos'],'ref':v['ref'],'alt':v['alt'],'rsids':','.join(v.get('rsids') or []),'exome_ac':ex.get('ac'),'exome_an':ex.get('an'),'exome_af':ex.get('af'),'exome_filters':','.join(ex.get('filters') or []),'genome_ac':gen.get('ac'),'genome_an':gen.get('an'),'genome_af':gen.get('af'),'genome_filters':','.join(gen.get('filters') or []),'joint_ac':joint.get('ac'),'joint_an':joint.get('an'),'joint_af':(joint.get('ac')/joint.get('an') if joint.get('an') else None),'joint_filters':','.join(joint.get('filters') or []),'major_consequence':tc.get('major_consequence'),'consequence_terms':','.join(tc.get('consequence_terms') or []),'hgvsc':tc.get('hgvsc'),'hgvsp':tc.get('hgvsp'),'is_mane_select':tc.get('is_mane_select'),'lof':tc.get('lof'),'lof_flags':tc.get('lof_flags'),'polyphen':tc.get('polyphen_prediction'),'sift':tc.get('sift_prediction')})
with open('/app/analysis/gnomad_XDH_variants.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t'); w.writeheader(); w.writerows(rows)
lof_terms={'stop_gained','frameshift_variant','splice_donor_variant','splice_acceptor_variant'}
lof=[r for r in rows if r['lof']=='HC' and not r['lof_flags'] and (r['joint_ac'] or 0)>0 and set(r['consequence_terms'].split(','))&lof_terms]
early=[]
for r in lof:
 m=re.search(r'p\.[A-Za-z]+(\d+)',r['hgvsp'] or '')
 r['protein_pos']=int(m.group(1)) if m else None
 if r['protein_pos'] is not None and r['protein_pos']<1000: early.append(r)
summary={'gene':j['data']['gene']['gene_id'],'symbol':j['data']['gene']['symbol'],'dataset':'gnomad_r4','reference_genome':'GRCh38','variants_total':len(rows),'high_confidence_lof_observed_no_flags':len(lof),'high_confidence_lof_joint_af_lt_1e-4':sum((r['joint_af'] or 0)<1e-4 for r in lof),'high_confidence_lof_protein_pos_lt_1000':len(early),'high_confidence_lof_protein_pos_lt_1000_joint_af_lt_1e-4':sum((r['joint_af'] or 0)<1e-4 for r in early),'missense_total':sum('missense_variant' in r['consequence_terms'] for r in rows),'synonymous_total':sum('synonymous_variant' in r['consequence_terms'] for r in rows)}
json.dump(summary,open('/app/analysis/gnomad_XDH_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2))
print('EARLY LOF EXAMPLES')
for r in sorted(early,key=lambda x:x['joint_af'] or 0)[:20]: print(r['variant_id'],r['hgvsc'],r['hgvsp'],r['joint_ac'],r['joint_an'],r['joint_af'],r['consequence_terms'])
