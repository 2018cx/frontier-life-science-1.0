import pathlib,re,pandas as pd,json
report=pathlib.Path('/app/proof/report.md').read_text()
print('REPORT bytes',len(report.encode()),'lines',len(report.splitlines()))
for bad in ['Arg?','nonsense','avatar','commercal','REKB','P–Fab','BRADYKININ','calpain','genotype-detail','FI XI','<0.6 AA','metadat\na']:
 assert bad not in report, ('artifact',bad)
# Atomic contact validation for all quoted nearest and aggregate numbers
for row in pd.read_csv('/app/analysis/tables/interface_summary.tsv',sep='\t').to_dict('records'):
 print('structure replicate integer validation',row["pdb"],row["complex"],row["epitope_residues_le4.5A"])
 assert str(row["epitope_residues_le4.5A"]) in report
contacts=pd.read_csv('/app/analysis/tables/antibody_target_contacts.tsv',sep='\t')
assert len(contacts)==1093
print('contact pair total',len(contacts))
triad=pd.read_csv('/app/analysis/tables/catalytic_atom_nearest_antibody.tsv',sep='\t')
r=triad.query("pdb == '4OGY' and complex == 'A-HL' and catalytic_residue == 'HIS434' and catalytic_atom == 'CB' and antibody_chain == 'H'").iloc[0]
assert r.nearest_antibody_residue=='ARG105' and r.nearest_antibody_atom=='CZ' and r.minimum_distance_A==3.365
assert '3.365 Å' in report
r=triad.query("pdb == '4OGY' and complex == 'A-HL' and catalytic_residue == 'SER578' and catalytic_atom == 'OG' and antibody_chain == 'H'").iloc[0]
assert r.nearest_antibody_atom=='CZ' and r.minimum_distance_A==3.901
print('exact nearest HCB',r.minimum_distance_A,'controlled atoms verified')
# Peptide fit and counts come from raw tables, not manually copied uncontrolled text.
fit=pd.read_csv('/app/analysis/tables/peptide_superposition_summary.tsv',sep='\t').iloc[0]
p=pd.read_csv('/app/analysis/tables/peptide_antibody_overlap.tsv',sep='\t')
assert fit.matched_CA_residues==239 and round(fit.target_only_CA_RMSD_A,3)==1.117
assert len(p)==150 and (p['complex']=='A-HL').sum()==75
s=p[p['complex']=='A-HL']; assert sum(s.min_distance_A<=2.5)==58 and sum(s.min_distance_A<=3)==65
print('peptide controls fit',fit.target_only_CA_RMSD_A,'atoms total',len(s),'overlap 2.5,3',sum(s.min_distance_A<=2.5),sum(s.min_distance_A<=3))
# gene full downloaded required no hae list
comp=pd.read_csv('/app/analysis/clinvar_HAE_comparison.tsv',sep='\t')
k=comp.set_index('gene').loc['KLKB1'];assert k.HAE_labeled_records==0 and k.downloaded_unique_records==389 and k.fully_downloaded
s=comp.set_index('gene').loc['SERPING1'];assert s.HAE_labeled_records==374 and s.Pathogenic_Likely_pathogenic_HAE==269 and s.downloaded_unique_records==942
print('genetics',k.to_dict(),s.to_dict())
trials=pd.read_csv('/app/analysis/fda_trial_table27_rates.tsv',sep='\t');r=trials[(trials.endpoint.str.startswith('Number of HAE Attacks from'))&(trials.arm=='LAN 300 Q2W')].iloc[0]
assert r.LS_mean==.26 and abs(r.rate_ratio_vs_placebo-.13198)<1e-5 and r.N==27
assert len(trials)==12 and list(trials.N.unique())==[41,28,29,27]
print('trials primary LS mean',r.LS_mean,'ratio',r.rate_ratio_vs_placebo)
# Qualitative antibody details exact source handles in run records
assert '607' in pathlib.Path('/app/data/imgt_lanadelumab.html').read_text() and '10265' in pathlib.Path('/app/data/imgt_mab607.html').read_text()
assert 'lanadelumab' in pathlib.Path('/app/data/imgt_10265_SeqDomDetails.html').read_text()
assert 'CDR' in pathlib.Path('/app/data/imgt_10265_SeqDomDetails.html').read_text()
print('identity and CDR source readback passed')
# Structural source paths table output sizes
for p in ['structure_results.txt','final_functional_check_results.txt','superpose_clean_results.txt','final_conservation_results.txt','interface_noncatalytic_results.txt','genetic_contrast_results.txt']:
 assert pathlib.Path('/app/analysis/'+p).exists()
print('all requested report and core artifact checks passed')
