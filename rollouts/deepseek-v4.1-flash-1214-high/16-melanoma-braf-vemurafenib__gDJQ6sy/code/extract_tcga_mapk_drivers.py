import tarfile,csv,io,json
rows=[]; files=0
fields=['Hugo_Symbol','Tumor_Sample_Barcode','Variant_Classification','Reference_Allele','Tumor_Seq_Allele2','Protein_Change','cDNA_Change','Chromosome','Start_position','End_position']
with tarfile.open('/app/analysis/tcga_skcm_maf.tar.gz','r:gz') as t:
 for m in t:
  if not m.name.endswith('.maf.txt'): continue
  files+=1; r=csv.DictReader(io.TextIOWrapper(t.extractfile(m),encoding='latin1'),delimiter='\t')
  for x in r:
   if x.get('Hugo_Symbol') in {'BRAF','NRAS','NF1'}: rows.append({k:x.get(k,'') for k in fields})
with open('/app/analysis/tcga_skcm_mapk_driver_mutations.tsv','w',newline='') as o:
 w=csv.DictWriter(o,fieldnames=fields,delimiter='\t'); w.writeheader(); w.writerows(rows)
print('files',files,'rows',len(rows),'by gene',{g:sum(x['Hugo_Symbol']==g for x in rows) for g in ['BRAF','NRAS','NF1']})
