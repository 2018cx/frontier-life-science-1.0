import glob,gzip,json
for k in glob.glob('*.part'):
 with open(k+'.tsv','w') as f:
  if k!='vcf.part':f.write(gzip.open(k[:-5],'rt').readline())
  try:
   for l in gzip.open(k,'rt'):
    if l.startswith('19\t') and 10000000<int(l.split('\t',2)[1])<10700000:f.write(l)
  except EOFError:pass
for k in ['vep']+glob.glob('rs*'):
 j=json.load(open(k))[0];print(j['id'],j['start'],j['allele_string'],[(t.get('transcript_id'),t.get('protein_start'),t.get('amino_acids'),t.get('codons')) for t in j['transcript_consequences'] if t.get('gene_symbol')=='TYK2'][:2])
