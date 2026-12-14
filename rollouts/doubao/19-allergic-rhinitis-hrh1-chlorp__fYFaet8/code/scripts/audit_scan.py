import subprocess, random, re
random.seed(7)
chunks=[l.split() for l in open('/tmp/chunks.txt')]
URL="https://storage.googleapis.com/pubchem/BigQuery/aid_sid_cid_acname_acvalue_aidname.txt"
audit=random.sample(chunks, 12)
ok=True
for idx,s,e in audit:
    r=subprocess.run(['curl','-s','--retry','3','-r',f'{s}-{e}',URL],capture_output=True,timeout=180)
    n2725=sum(1 for ln in r.stdout.decode('utf8','ignore').splitlines() if re.match(r'\d+\|\d+\|2725\|',ln))
    nh1=sum(1 for ln in r.stdout.decode('utf8','ignore').splitlines() if re.search(r'histamine h1|hrh1|h1 receptor|h1r ',ln.lower()))
    import os
    f1=f'/app/analysis/data/pc_scan/cid2725.{idx}'; f2=f'/app/analysis/data/pc_scan/h1.{idx}'
    m1=sum(1 for _ in open(f1)) if os.path.exists(f1) else 0
    m2=sum(1 for _ in open(f2)) if os.path.exists(f2) else 0
    status='OK' if (m1==n2725 and m2==nh1) else 'MISMATCH'
    if status!='OK': ok=False
    print(f'chunk {idx}: refetch cid2725={n2725} h1={nh1} | saved {m1}/{m2} {status}')
print('AUDIT', 'PASS' if ok else 'FAIL')
