#!/usr/bin/env python3
import json, os
p='/app/proof/report.md'
assert os.path.exists(p) and os.path.getsize(p)>=200
s=json.load(open('/app/analysis/tables/evidence_summary.json'))
assert s['gtex']['Artery_Coronary']==53.2327
assert s['raw_acly_eqtl_artery_coronary']['n_variants']==151
assert s['ldl_gcst90018961_region']['eqtl_rsid_overlap']==154
assert s['exploratory_eqtl_mr']['n_iv']==4
assert s['pdb']['bempedoic_in_acly_pdb'] is False
assert s['chemistry']['mcs_bemp_etc_coa']['atoms']==23
print('REPORT_BYTES',os.path.getsize(p))
print('VERIFICATION_OK')
