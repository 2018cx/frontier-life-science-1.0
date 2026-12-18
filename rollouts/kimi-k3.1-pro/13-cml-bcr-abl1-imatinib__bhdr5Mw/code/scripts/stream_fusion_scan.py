import requests,gzip,io,sys,os,json,re,hashlib,time,concurrent.futures
from Bio.Seq import Seq
# DepMap coordinates identify the p210 chr22 splice donor from raw Star-Fusion calls.
jc=__import__('pandas').read_csv('analysis/data/DepMap23Q2_OmicsFusionFiltered.csv').query("ModelID == 'ACH-000551' and FusionName == 'BCR--ABL1'").iloc[0]
left=int(jc.LeftBreakpoint.rsplit(':',2)[1]); right=int(jc.RightBreakpoint.rsplit(':',2)[1])
print('BREAKPOINTS',left,right,flush=True)
try:
 a=requests.get(f'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.13_GRCh37/seqs_for_alignment_pipelines.ucsc_ids/chr22.fa.gz',timeout=60)
 print('GENOME_RESPONSE',len(a.content))
except:pass
meta={'CP1':('SRX7141159','SRR10446448'),'CP2':('SRX7141160','SRR10446449'),'CP3':('SRX7141161','SRR10446450'),'control1':('SRX7141155','SRR10446444')}
LIMIT_VIEWS=1_500_000
sock=requests.Session()
records=[]
for name,(srx,srr) in meta.items():
 r=sock.get('https://www.ebi.ac.uk/ena/portal/api/filereport',params={'accession':srr,'result':'read_run','fields':'fastq_ftp,fastq_md5','format':'json'},timeout=40).json()[0]
 open(f'analysis/data/{name}_{srr}_ena.json','w').write(json.dumps(r,indent=2))
 forward,reverse=['https://'+u for u in r['fastq_ftp'].split(';')]
 # Fetch 60 MB read1 as a block, split gzip files have read 100 bp and line wrapping.
 print('START',name,forward,flush=True)
 resp=sock.get(forward,headers={'Range':'bytes=0-60000000'},timeout=240)
 print('HTTP',name,resp.status_code,len(resp.content),flush=True)
 open(f'analysis/data/raw_fastq/{name}_{srr}_1.fastq.gz.part','wb').write(resp.content)
 print('STATUS',name,'bytes',len(resp.content),flush=True)
 # parse stream, graceful truncation
 records=[]
with requests.Session() as requestsession:pass
