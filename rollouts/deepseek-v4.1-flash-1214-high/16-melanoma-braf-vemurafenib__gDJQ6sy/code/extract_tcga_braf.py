import tarfile,csv,io,json
rows=[]; files=0
fields=['Hugo_Symbol','Tumor_Sample_Barcode','Variant_Classification','Reference_Allele','Tumor_Seq_Allele2','Protein_Change','cDNA_Change','Chromosome','Start_position','End_position']
with tarfile.open('/app/analysis/tcga_skcm_maf.tar.gz','r:gz') as t:
 for m in t:
  if not m.name.endswith('.maf.txt'): continue
  files+=1; f=t.extractfile(m); r=csv.DictReader(io.TextIOWrapper(f,encoding="latin1"),delimiter='\t')
  for x in r:
   if x.get('Hugo_Symbol')=='BRAF': rows.append({k:x.get(k,'') for k in fields})
with open('/app/analysis/tcga_skcm_braf_mutations.tsv','w',newline='') as o:
 w=csv.DictWriter(o,fieldnames=fields,delimiter='\t'); w.writeheader(); w.writerows(rows)
print(json.dumps({'maf_files':files,'braf_rows':len(rows),'v600e_rows':sum('p.V600E'==x['Protein_Change'] for x in rows),'v600e_unusual_notation':[x['Protein_Change'] for x in rows if 'V600E' in x['Protein_Change']][:20]},indent=2))
