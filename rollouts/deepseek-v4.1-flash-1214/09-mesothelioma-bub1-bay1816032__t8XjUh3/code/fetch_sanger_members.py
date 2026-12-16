import sys,os,zipfile,gzip
sys.path.insert(0,os.path.dirname(__file__));import httpzip
u='https://cog.sanger.ac.uk/cmp/download/Project_score_raw_counts.zip'
sel=['Project_score_raw_counts/Release1/raw_sgrna_counts/H226_c90R1.read_count.tsv.gz','Project_score_raw_counts/Release1/raw_sgrna_counts/H226_c90R2.read_count.tsv.gz','Project_score_raw_counts/Release1/raw_sgrna_counts/H226_c90R3.read_count.tsv.gz']
os.makedirs('analysis/data/sanger_h226',exist_ok=True)
with zipfile.ZipFile(httpzip.HTTPRange(u)) as z:
 for p in sel:
  out='analysis/data/sanger_h226/'+os.path.basename(p);print('fetching',p,flush=True)
  with z.open(p) as r,open(out,'wb') as w:
   while True:
    c=r.read(262144)
    if not c:break
    w.write(c)
  print(out,os.path.getsize(out),flush=True)
