import sys,time,hashlib; sys.path.insert(0,'/app/analysis'); from tabix_remote import *
idx=TabixIndex(open('/app/data/raw/gtex_artery_coronary.tbi','rb').read())
ch=idx.chunks('17',41866908,41930551)
bg=RemoteBGZF('https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/Artery_Coronary.tsv.gz')
# Every relevant BGZF block intersects the region. Reconstruct exact bytes to safely parse lines.
start_comp=ch[0][0]>>16; stop_comp=ch[-1][1]>>16
blobs=[]
for co,cl,p,_ in bg.iter_blocks(start_comp,stop_comp,max_blocks=200):
 blobs.append((co,p))
 if co>=stop_comp: break
# Find line-boundary common prefix across consecutive blocks, then scan combined data
# BGZF blocks may split lines. Keep partial tail and prepend to next block.
full=bytearray(); carry=b''
for co,p in blobs:
    buf=carry+p
    if buf.endswith(b'\n'):
        full.extend(buf); carry=b''
    else:
        k=buf.rfind(b'\n')
        if k>=0:
            full.extend(buf[:k+1]); carry=buf[k+1:]
        else:
            carry=buf
concat=bytes(full); concat=concat[concat.find(b'\n')+1:] if b'\n' in concat else concat
rows=[]
for line in concat.splitlines():
 f=line.decode(errors='replace').split('\t')
 if len(f)==18 and f[6]=='ENSG00000131473':
  c=int(f[13])
  if 41866908<=c<=41930551: rows.append(f)
print('ACLY rows',len(rows))
print('unique variants',len(set(r[0] for r in rows)),'p<0.05',sum(float(r[2])<0.05 for r in rows),'minp',min(float(r[2]) for r in rows))
print('beta signs',sum(float(r[8])>0 for r in rows),sum(float(r[8])<0 for r in rows))
hdr=['variant','r2','pvalue','molecular_trait_object_id','molecular_trait_id','maf','gene_id','median_tpm','beta','se','an','ac','chromosome','position','ref','alt','type','rsid']
rows.sort(key=lambda r:float(r[2]))
print('top p')
for r in rows[:15]: print(r[0],r[2],r[4],r[7],r[8],r[9],r[10],r[11],r[17])
open('/app/data/raw/gtex_artery_coronary_acly.tsv','w').write('\t'.join(hdr)+'\n'+'\n'.join('\t'.join(r) for r in rows)+'\n')
