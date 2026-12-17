"""Keep the verbatim columns used in the analysis, with complete model rows."""
from pathlib import Path
import csv,gzip,sys
source=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'data'
dest=Path(__file__).parent/'data'/'depmap_inputs';dest.mkdir(exist_ok=True)
spec={
 'CRISPRGeneEffect.csv':'PRMT5 WDR77 PRMT1 RB1 CDK4 CCND1 RPA3 POLR2D OR2J3 ACTL7A CDK6 ESR1',
 'OmicsExpressionProteinCodingGenesTPMLogp1.csv':'PRMT5 RB1 ESR1 MTAP MKI67 PGR ERBB2',
 'OmicsSomaticMutationsMatrixDamaging.csv':'RB1 TP53',
 'OmicsAbsoluteCNGene.csv':'RB1 MTAP PRMT5'
}
for name,genes in spec.items():
 with (source/name).open(newline='') as f, gzip.open(dest/(name+'.gz'),'wt',newline='') as o:
  r=csv.reader(f); w=csv.writer(o);header=next(r); wanted=set(genes.split()); cols=[0]+[i for i,x in enumerate(header[1:],1) if x.split(' ')[0] in wanted]
  assert len(cols)==len(wanted)+1
  w.writerow([header[i] for i in cols]); n=0
  for row in r:
   assert len(row)==len(header)
   w.writerow([row[i] for i in cols]);n+=1
 print(name, n, 'rows;',len(cols)-1,'gene columns')
