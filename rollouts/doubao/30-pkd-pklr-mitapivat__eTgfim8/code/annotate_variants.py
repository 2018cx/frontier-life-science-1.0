import json, pysam, math
from Bio.Seq import Seq
RES='/app/proof/results'
# load CDS and validate against UniProt R-type
cds=''.join(l.strip() for l in open('/app/data/enst_cds.fa') if not l.startswith('>'))
prot=str(Seq(cds).translate())
R_seq=''.join(l.strip() for l in open('/app/data/P30613-1.fasta') if not l.startswith('>'))
print('CDS len', len(cds), 'translation len', len(prot))
print('translation == UniProt R-type (incl stop):', prot.rstrip('*')==R_seq, '| first codons', prot[:10], 'tail', prot[-5:])
# transcript/exon geometry (minus strand). CDS spans translation start..end
d=json.load(open('/app/data/enst.json'))
tl_start, tl_end = d['Translation']['start'], d['Translation']['end']
exons=sorted([(e['start'],e['end']) for e in d['Exon']])
# build cds_index (0-based along + strand of CDS) -> genomic coordinate, minus strand walk
genomic=[]  # genomic coords in CDS order (first nt of CDS = highest genomic coord)
for (s,e) in sorted(exons, reverse=True):
    lo=max(s,tl_start); hi=min(e,tl_end)
    if lo<=hi:
        for g in range(hi, lo-1, -1):
            genomic.append(g)
assert len(genomic)==len(cds), (len(genomic),len(cds))
g2i={g:i for i,g in enumerate(genomic)}
codon_table={}
AA1={'A':'A','R':'R','N':'N','D':'D','C':'C','Q':'Q','E':'E','G':'G','H':'H','I':'I','L':'L','K':'K',
'M':'M','F':'F','P':'P','S':'S','T':'T','W':'W','Y':'Y','V':'V','*':'*'}
def annotate_snv(pos, ref, alt):
    if pos not in g2i: return None
    i=g2i[pos]
    # minus strand: genomic ref allele is reverse complement of CDS nucleotide
    cds_ref=str(Seq(ref).reverse_complement()); cds_alt=str(Seq(alt).reverse_complement())
    if cds[i]!=cds_ref:
        return {'error':'reference_mismatch','expected':cds[i],'got':cds_ref}
    new=cds[:i]+cds_alt+cds[i+1:]
    cod=i//3
    old_codon=cds[cod*3:cod*3+3]; new_codon=new[cod*3:cod*3+3]
    old_aa=str(Seq(old_codon).translate()); new_aa=str(Seq(new_codon).translate())
    return {'cds_index':i,'codon0':cod,'protein_pos1':cod+1,'old_aa':old_aa,'new_aa':new_aa,
            'change':f'p.{old_aa}{cod+1}{new_aa}','splice':'coding'}
# parse PLP tsv
plp=[]
for line in open(f'{RES}/plp_variants.tsv').read().splitlines()[1:]:
    pos,ref,alt,sig,cons,rs,hgvs,rev=line.split('\t')
    plp.append({'pos':int(pos),'ref':ref,'alt':alt,'sig':sig,'cons':cons,'rs':rs,'hgvs':hgvs})
ann=[]
for r in plp:
    a=annotate_snv(r['pos'],r['ref'],r['alt']) if len(r['ref'])==1 and len(r['alt'])==1 else {'note':'indel'}
    r['annotation']=a
    ann.append(r)
# protein-position hits
miss=[r for r in ann if r.get('annotation') and r['annotation'].get('new_aa') and r['annotation']['old_aa']!=r['annotation']['new_aa'] and r['annotation']['new_aa']!='*']
nonsense=[r for r in ann if r.get('annotation') and r['annotation'].get('new_aa')=='*']
print('\nannotated missense:', len(miss), 'nonsense:', len(nonsense))
for target in [(384,'M'),(479,'H'),(486,'W')]:
    hit=[r for r in ann if r.get('annotation') and r['annotation'].get('protein_pos1')==target[0]]
    print('PDB-mutant check', target, '->', [(h['annotation']['change'],h['sig']) for h in hit])
# show all annotated protein changes
changes=sorted({r['annotation']['change'] for r in miss})
print('\nall distinct missense changes (',len(changes),'):')
print(', '.join(changes))
ns=sorted({r['annotation']['change'] for r in nonsense})
print('\nnonsense changes:', ns)
json.dump(ann, open(f'{RES}/plp_annotated.json','w'), indent=1, default=str)
# protein positions of missense for structure mapping
pos_list=sorted({r['annotation']['protein_pos1'] for r in miss})
json.dump({'missense_positions':pos_list,
           'nonsense_positions':sorted({r['annotation']['protein_pos1'] for r in nonsense})},
          open(f'{RES}/protein_positions.json','w'))
print('\nsaved annotations')
