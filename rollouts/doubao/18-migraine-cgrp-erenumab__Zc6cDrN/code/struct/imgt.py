import pyhmmer
HMM_PATH='/home/agent/.local/lib/python3.12/site-packages/anarci/dat/HMMs/ALL.hmm'
def imgt_number(seq):
    """Return ({seq_pos_1based: IMGT_pos} incl. insertion carry-forward), hmm name, score."""
    alpha=pyhmmer.easel.Alphabet.amino()
    dsq=pyhmmer.easel.TextSequence(sequence=seq, name=b'q').digitize(alpha)
    with pyhmmer.plan7.HMMFile(HMM_PATH) as hf:
        tophits=list(pyhmmer.hmmer.hmmscan([dsq], hf))[0]
    tophits.sort()
    aln=tophits[0].domains[0].alignment
    hmm=aln.hmm_sequence; tgt=aln.target_sequence
    t0=aln.target_from
    exact={}; hpos=0; tpos=t0; last=None
    v_end=t0
    for hc,tc in zip(hmm,tgt):
        if hc!='.': hpos+=1
        if tc!='-':
            if hc!='.':
                exact[tpos+1]=hpos; last=hpos
            elif last is not None:
                exact[tpos+1]=last  # insertion: carry forward enclosing IMGT pos
            tpos+=1; v_end=tpos
    return exact, str(tophits[0].name), float(tophits[0].score), v_end
def region(imgt_pos):
    if imgt_pos is None: return 'out-of-V-domain'
    if 27<=imgt_pos<=38: return 'CDR1'
    if 56<=imgt_pos<=65: return 'CDR2'
    if 105<=imgt_pos<=117: return 'CDR3'
    return 'framework'
