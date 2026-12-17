# Fixed compact panels: canonical SAC transducers (excluding test gene), division, replication and reference genes.
sac = "MAD1L1 MAD2L1 BUB1B BUB3 TTK CDC20".split()
mit = "CDK1 CCNB1 PLK1 AURKA AURKB KIF11 TOP2A MKI67".split()
rep = "MCM2 MCM3 MCM4 MCM5 MCM6 MCM7 PCNA RRM2".split()
hk = "TBP PPIA RPLP0 HPRT1 ACTB GAPDH".split()
panels = dict(SAC=sac, mitosis=mit, replication=rep, reference=hk)
