from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from collections import Counter,defaultdict
import json,re,statistics
BASE='/app/analysis'
refs={'A':json.load(open(BASE+'/raw/uniprot_C3W5S0.json'))['sequence']['value'],
      'B':json.load(open(BASE+'/raw/uniprot_Q5V8Z9.json'))['sequence']['value']}
aligner=Align.PairwiseAligner(); aligner.mode='global'; aligner.substitution_matrix=substitution_matrices.load('BLOSUM62'); aligner.open_gap_score=-10; aligner.extend_gap_score=-.5; aligner.end_gap_score=0

def map_to_ref(ref,seq):
    al=aligner.align(ref,seq)[0]
    out=[]
    t,q=al.indices
    m={int(i):(seq[int(j)] if j>=0 else '-') for i,j in zip(t,q) if i>=0}
    return ''.join(m.get(i,'-') for i in range(len(ref)))

def align_text(ref):
    # shortcuts used nowhere; facade for cross-type
    return map_to_ref

def summarize(typ):
    ref=refs[typ]
    recs=[r for r in SeqIO.parse(BASE+f'/raw/ncbi_pa_{typ}.faa','fasta') if 650<=len(r.seq)<=760]
    uniq={str(r.seq):r.description for r in recs}
    mapped=[]; identities=[]; coverages=[]
    for seq,desc in uniq.items():
        m=map_to_ref(ref,seq)
        cov=sum(x!='-' for x in m)/len(ref)
        if cov<.98: continue
        mapped.append((m,desc))
        identities.append(sum(a==b for a,b in zip(ref,m))/len(ref))
        coverages.append(cov)
    counts=[Counter(m[i] for m,_ in mapped) for i in range(len(ref))]
    sites=({
      'A':{'tyr24':24,'ala36':36,'ile38':38,'his41':41,'glu80':80,'asp108':108,'glu119':119,'ile120':120,'tyr130':130,'lys134':134,'glu198':198},
      'B':{'tyr24':24,'ala60':60,'ile38':38,'his41':41,'glu81':81,'asp109':109,'asp119':119,'glu120':120,'val121':121,'tyr131':131,'lys135':135,'glu201':201}
    })[typ]
    site_stats={name:{'position':pos,'ref':ref[pos-1],'counts':dict(sorted(counts[pos-1].items(),key=lambda x:-x[1]))} for name,pos in sites.items()}
    combined_sets=({'A':[(41,'H'),(80,'E'),(108,'D'),(119,'E'),(120,'I')],
                    'B':[(41,'H'),(81,'E'),(109,'D'),(120,'E'),(121,'V')]})[typ]
    combined=sum(all(m[pos-1]==aa for pos,aa in combined_sets) for m,_ in mapped)
    drug_pocket_sets=({'A':[(24,'Y'),(38,'I'),(130,'Y'),(134,'K')],
                       'B':[(24,'F'),(38,'I'),(131,'Y'),(135,'K')]})[typ]
    combined_drug=sum(all(m[pos-1]==aa for pos,aa in drug_pocket_sets) for m,_ in mapped)
    # A subtype strata, parsed from provenance text
    strata={}
    if typ=='A':
      groups=defaultdict(list)
      for m,d in mapped:
        mm=re.search(r'\(([H][0-9]{1,2}[A-Z][0-9]?)\)',d); groups[mm.group(1) if mm else 'unspecified'].append(m)
      for g,ms in groups.items():
        if len(ms)>=10:
          strata[g]={'n':len(ms),'metal_sites':{name:round(sum(m[pos-1]==aa for m in ms)/len(ms),4) for name,pos,aa in [('H41',41,'H'),('E80',80,'E'),('D108',108,'D'),('E119',119,'E'),('I120',120,'I'),('K134',134,'K'),('I38',38,'I')]}}
    return {'type':typ,'reference_uniprot':{'A':'C3W5S0','B':'Q5V8Z9'}[typ],'reference_length':len(ref),'records_with_length_650_760':len(recs),'unique_sequences':len(uniq),'sequences_passing_98pct_reference_coverage':len(mapped),'reference_coverage_range':[round(min(coverages),4),round(max(coverages),4)],'full_length_identity_to_reference':{'median':round(statistics.median(identities),4),'min':round(min(identities),4),'max':round(max(identities),4)},'domain_1_197_identity_to_reference':{'median':round(statistics.median(sum(a==b for a,b in zip(ref[:197],m[:197]))/197 for m,_ in mapped),4),'min':round(min(sum(a==b for a,b in zip(ref[:197],m[:197]))/197 for m,_ in mapped),4)},'site_conservation':site_stats,'combined_metal_apparatus_exact':{'n':combined,'fraction':round(combined/len(mapped),4)},'combined_closed_pocket_sites_exact':{'n':combined_drug,'fraction':round(combined_drug/len(mapped),4)},'subtype_strata':strata}

out={t:summarize(t) for t in 'AB'}
# canonical A/B comparison. map A reference onto B reference, restrict A domain 1-197
bm=map_to_ref(refs['B'],refs['A'])
avalb=[(a,b) for a,b in zip(refs['A'][:197],bm[:197])]
out['cross_type_domain_alignment']={'A_domain_positions':197,'positions_with_B_alignment':sum(b!='-' for a,b in avalb),'identical':sum(a==b and b!='-' for a,b in avalb),'identity_of_A_domain_positions':round(sum(a==b for a,b in avalb)/197,4),'B_gaps':sum(b=='-' for a,b in avalb)}
json.dump(out,open(BASE+'/processed/sequence_conservation.json','w'),indent=2)
for t in 'AB':
 d=out[t]; print('\nTYPE',t,'ref',d['reference_length'],'records',d['records_with_length_650_760'],'unique',d['unique_sequences'],'passing',d['sequences_passing_98pct_reference_coverage'],'coverage',d['reference_coverage_range'],'identity',d['full_length_identity_to_reference'],'domain identity',d['domain_1_197_identity_to_reference'])
 for k,v in d['site_conservation'].items(): print(k,v)
 print('strata',d['subtype_strata'])
print('CROSS',out['cross_type_domain_alignment'])
