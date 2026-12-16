import pandas as pd,pysam,concurrent.futures,requests
D=pd.read_csv('data/raw/gt_matching',sep='\t'); tissues=['liver','coronary_artery','aorta','thyroid','left_ventricle','skeletal_muscle']; print(D[(D.study_label=='GTEx') & D.sample_group.str.contains('liver|coronary|aorta|thyroid|ventric|skeletal',case=False) & D.quant_method.eq('ge')][['sample_group','dataset_id','sample_size']].to_string(index=False),flush=True)
d=D[(D.study_label=='GTEx') & D.sample_group.str.contains('liver|coronary|aorta|thyroid|ventric|skeletal',case=False) & D.quant_method.eq('ge')]
def f(z):
 u=z.ftp_path.replace('ftp://','https://'); k=z.dataset_id
 try:
  with pysam.TabixFile(u) as t:
   chrom='chr17' if 'chr17' in t.contigs else '17'; n=0
   with open('analysis/tables/'+k+'_ACLY.tsv','w') as out:
    for l in t.header: print(l,file=out)
    for line in t.fetch(chrom,40866915,42930551):
     if 'ENSG00000131473' in line:print(line,file=out);n+=1
   print(k,z.sample_group,n,t.header[:1],flush=True)
 except Exception as e:print(k,z.sample_group,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(8) as e:list(e.map(f,d.itertuples()))
