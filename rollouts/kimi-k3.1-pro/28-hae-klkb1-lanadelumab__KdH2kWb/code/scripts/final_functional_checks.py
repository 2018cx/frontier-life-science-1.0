import json,pathlib,csv
out=pathlib.Path('/app/analysis')
# Structural target engineering exactness uses raw entity sequence mapped to native Uniprot positions
seq=json.load(open('/app/data/P03952.json'))['sequence']['value']
for pdb in ['4OGX','4OGY']:
 x=json.load(open('/app/data/structures/'+pdb+'_1.json'))
 seq2=x['entity_poly']['pdbx_seq_one_letter_code_can'];native=''.join(seq[i-1] for i in range(391,391+len(seq2)))
 print('native target changes',pdb,[(i+391,native[i],seq2[i]) for i in range(len(seq2)) if native[i]!=seq2[i]])
# Exact construct length in mAb primary raw and PDB sequence (not assuming intact commercial drug)
h=json.load(open('/app/data/structures/4OGY_2.json'))['entity_poly']['pdbx_seq_one_letter_code_can']
l=json.load(open('/app/data/structures/4OGY_3.json'))['entity_poly']['pdbx_seq_one_letter_code_can']
print('PDB H length',len(h),'L length',len(l),'Htail',h[-15:])
# Derive native CDR paratope listing using IMGT region definitions and PDB contact list
cs=list(csv.DictReader(open('/app/analysis/tables/antibody_target_contacts.tsv'),delimiter='\t'))
hmap={27:'CDR1',28:'CDR1',29:'CDR1',31:'CDR1',101:'CDR3',102:'CDR3',103:'CDR3',104:'CDR3',105:'CDR3',106:'CDR3',107:'CDR3',108:'CDR3'}
print('mapped heavy positions to VH CDR1 27-31 and CDR3 101-108',hmap)
# Exact primary mutant target details
for acc in ['P05155','P03952','P01042']:
 d=json.load(open('/app/data/'+acc+'.json'))
 print('\n###',acc,'feature controls')
 for f in d['features']:
  if f['type']=='DISEASE VARIANT':
   txt=json.dumps(f)
   if acc=='P03952':'no' if False else json.dumps(f)[:1000]
   if acc=='P03952':print(f)
# Important curated no-new-association statement vs relevant gene claims: Verify date of related files
for g in ['SERPING1','KLKB1','F12','PLG']:
 import csv
 rows=list(csv.DictReader(open(out/f'clinvar_{g}.tsv') if (out/f'clinvar_{g}.tsv').exists() else open(out/'clinvar_related_HAE_detail.tsv'), delimiter='\t'))
 print('clinvar original analysis rows',g,len(rows))
