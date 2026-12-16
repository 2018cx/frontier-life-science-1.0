exec(open('cells.py').read())
print('fraction positive and counts per million');
for typ in ['EC','Epi','Mast','Fib']:
 for d,z in x[x.group==typ].groupby('donor'):
  print(typ,d,len(z),z.pos.sum(),round(z.pos.mean()*100,2),round(z.HRH1.sum()*1e6/z.umi.sum(),2),'HDC+',sum(z.HDC>0))
print('EC positives');print(x[(x.group=='EC')&x.pos][['donor','lane','HRH1','umi']+sets['EC'].split()].to_string(index=False));print('lane marker QC');print(x.groupby('lane')[['VWF','CLDN5','EPCAM','KRT8','PTPRC','COL1A1','TPSAB1','HDC','HRH1']].sum().to_string())
