import pandas as pd,pathlib
p='/app/analysis/final_conservation_results.txt'
x=pd.read_csv('/app/analysis/protease_epitope_alignment.tsv',sep='\t')
e=x[~x.target_residue.isin([434,483,578])]
print(e.groupby(['other_gene','other_acc']).identical.agg(['sum','count']).to_string())
print('Catalytic excluded leave 34 chosen target residues; still sequence prediction not affinity')
e.groupby(['other_gene','other_acc']).identical.agg(['sum','count']).to_csv('/app/analysis/protease_epitope_noncatalytic_summary.tsv',sep='\t')
print('Target rigid alignment current rmsd and comparison separate copies no overlap after aligning to A, do not infer conformations in same biological unit cell')
