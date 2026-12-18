import pathlib,json
p=pathlib.Path('/app/analysis/scripts/analyze_structure_final.py')
s=p.read_text();i=s.index('# Raw PDB sequence identity / residue ontology')
s=s[:i]+'\n'
p=pathlib.Path('/app/analysis/scripts/structure_metrics.py');p.write_text(s)
