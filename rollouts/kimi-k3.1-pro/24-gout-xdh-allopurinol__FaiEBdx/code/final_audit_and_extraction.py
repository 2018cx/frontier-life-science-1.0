import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser
from scipy import stats

ROOT = Path('/app')
RAW = ROOT / 'data/raw'
OUT = ROOT / 'analysis/tables'


def measurements(nct, index):
    data = json.loads((RAW / f'ctg_{nct}.json').read_text())
    outcome = data['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][index]
    groups = {group['id']: group['title'] for group in outcome.get('groups', [])}
    denominators = {
        count['groupId']: int(count['value'])
        for denominator in outcome.get('denoms', [])
        for count in denominator['counts']
    }
    records = []
    for measure_class in outcome.get('classes', []):
        for category in measure_class.get('categories', []):
            for record in category.get('measurements', []):
                records.append({
                    'group': groups[record['groupId']],
                    'class': measure_class.get('title'),
                    'n': denominators.get(record['groupId']),
                    **record,
                })
    return outcome, records


clinical = {}
for nct, index in [('NCT02279641', 2), ('NCT02279641', 4), ('NCT02279641', 5), ('NCT00174915', 0), ('NCT00174915', 3), ('NCT00174915', 9), ('NCT00102440', 4), ('NCT00102440', 5), ('NCT00102440', 7), ('NCT00102440', 8), ('NCT01451645', 0), ('NCT00819585', 2), ('NCT02956278', 1)]:
    outcome, records = measurements(nct, index)
    clinical[f'{nct}:{index}'] = {
        'title': outcome['title'], 'time_frame': outcome.get('timeFrame'),
        'parameter': outcome.get('paramType'), 'dispersion': outcome.get('dispersionType'),
        'unit': outcome.get('unitOfMeasure'), 'measurements': records,
        'analyses': outcome.get('analyses'),
    }
    print('\nTRIAL', nct, index, outcome['title'])
    print('TIMEFRAME', outcome.get('timeFrame'), 'PARAMETER', outcome.get('paramType'), 'DISPERSION', outcome.get('dispersionType'))
    for record in records:
        print(record)
    if nct == 'NCT00174915' and index == 9:
        print('REGISTERED P-VALUES', [(x['groupIds'], x['pValue'], x['statisticalMethod']) for x in outcome['analyses']])

urate_arms = measurements('NCT00174915', 3)[1]
urate_arm = next(row for row in urate_arms if row['group'] == 'Allopurinol QD')
urate_placebo = next(row for row in urate_arms if row['group'] == 'Placebo QD')
difference = float(urate_arm['value']) - float(urate_placebo['value'])
s1, s0 = float(urate_arm['spread']), float(urate_placebo['spread'])
n1, n0 = urate_arm['n'], urate_placebo['n']
v1, v0 = s1**2 / n1, s0**2 / n0
se = math.sqrt(v1 + v0)
df = (v1 + v0)**2 / (v1**2 / (n1 - 1) + v0**2 / (n0 - 1))
ci = stats.t.interval(0.95, df, loc=difference, scale=se)
welch = {'difference': difference, 'CI95': ci, 'df': df, 'P': 2 * stats.t.sf(abs(difference / se), df), 'n': [n1, n0]}
print('\nWELCH URATE DESCRIPTIVE CONTRAST', welch)

colchicine = measurements('NCT01451645', 0)[1]
placebo, treatment = colchicine[0], colchicine[1]
difference = float(placebo['value']) - float(treatment['value'])
n1, n0 = placebo['n'], treatment['n']
v1 = float(placebo['spread'])**2 / n1
v0 = float(treatment['spread'])**2 / n0
se = math.sqrt(v1 + v0)
df = (v1 + v0)**2 / (v1**2 / (n1 - 1) + v0**2 / (n0 - 1))
ci = stats.t.interval(0.95, df, loc=difference, scale=se)
colchicine_contrast = {'placebo_minus_colchicine': difference, 'CI95': ci, 'df': df, 'P': 2 * stats.t.sf(abs(difference / se), df), 'n': [n1, n0]}
print('\nWELCH COLCHICINE DESCRIPTIVE CONTRAST', colchicine_contrast)

with gzip.open(RAW / 'GCST90077877_buildGRCh38.tsv.gz', 'rt') as handle:
    reader = csv.DictReader(handle, delimiter='\t')
    variants = [row for row in reader if row['chromosome'] == '2' and 31084320 <= int(row['base_pair_location']) <= 31664756]
variants.sort(key=lambda row: float(row['p_value']))
gout = {
    'archive_rows': reader.line_num - 1,
    'window_GRCh38': 'chr2:31084320-31664756',
    'window_variants': len(variants),
    'gene_body_variants': sum(31334320 <= int(row['base_pair_location']) <= 31414756 for row in variants),
    'common_EAF_gt_0.01': sum(float(row['effect_allele_frequency']) > 0.01 for row in variants),
    'significant_P_lt_5e-8': sum(float(row['p_value']) < 5e-8 for row in variants),
    'local_bonferroni_0.05_over_213': 0.05 / len(variants),
    'minimum_row': variants[0],
}
print('\nUKB GOUT', json.dumps(gout, indent=2))

for name in ['allopurinol', 'oxypurinol']:
    identity = json.loads((RAW / f'pubchem_identity_{name}.json').read_text())['PropertyTable']['Properties'][0]
    print('\nCHEMICAL', name, identity)
ligand = json.loads((RAW / 'rcsb_chemcomp_141.json').read_text())
oxy_identity = json.loads((RAW / 'pubchem_identity_oxypurinol.json').read_text())['PropertyTable']['Properties'][0]
identity = {'PDB141_formula': ligand['chem_comp']['formula'], 'PDB141_InChIKey': ligand['rcsb_chem_comp_descriptor']['InChIKey'], 'PubChem_oxypurinol_InChIKey': oxy_identity['InChIKey']}
identity['InChIKey_match'] = identity['PDB141_InChIKey'] == identity['PubChem_oxypurinol_InChIKey']
print('IDENTITY CHECK', identity)

model = next(MMCIFParser(QUIET=True).get_structure('3BDJ', str(RAW / '3bdj.cif')).get_models())
distances = {}
for chain in model:
    oxypurinol = next(residue for residue in chain if residue.resname == '141')
    moco = next(residue for residue in chain if residue.resname == 'EAK')
    distances[chain.id] = float(oxypurinol['N8'] - moco['MO1'])
print('3BDJ N8-Mo distances', distances)

with gzip.open(RAW / 'GSE312908_TPM_fetch.gz', 'rt') as handle:
    reader = csv.reader(handle, delimiter='\t')
    header = next(reader)
    wanted = {'Il1b', 'Cxcl2', 'Nlrp3', 'Xdh'}
    tpm = {}
    strains = {'s1': 'C57', 's2': 'BALB/c', 's3': 'NOD', 's4': 'DBA'}
    for row in reader:
        gene = row[7].split('|')[0]
        if gene not in wanted:
            continue
        for prefix, strain in strains.items():
            baseline = np.median([float(row[i]) for i, name in enumerate(header) if name == prefix + 'PBS'])
            treated = np.median([float(row[i]) for i, name in enumerate(header) if name == prefix + 'MSUc5h'])
            tpm[f'{strain}:{gene}'] = {'PBS_median': float(baseline), 'MSU_5h_median': float(treated), 'median_ratio': float(treated / baseline)}
print('\nC57 TPM', {key: value for key, value in tpm.items() if key.startswith('C57:')})
print('ALL STRAINS XDH', {key: value for key, value in tpm.items() if key.endswith(':Xdh')})

summary = {'clinical': clinical, 'Welch_urate': welch, 'Welch_colchicine': colchicine_contrast, 'UKB_gout': gout, 'ligand_identity': identity, 'distance_3BDJ': distances, 'TPM': tpm}
(OUT / 'final_audit.json').write_text(json.dumps(summary, indent=2))
print('\nINPUT HASHES')
for name in ['GUGC_MetaAnalysis_Results_Gout.csv.zip', 'Gout_GUGC.verified', 'GSE312908_TPM_fetch.gz']:
    digest = hashlib.sha256((RAW / name).read_bytes()).hexdigest()
    print(name, digest)

# Exact evidence of the rejected ZIP: full byte consumption leaves no end record.
import struct
import zlib
payload = (RAW / 'GUGC_MetaAnalysis_Results_Gout.csv.zip').read_bytes()
zip_header = struct.unpack_from('<4s5H3I', payload, 0)
compression = zip_header[3]
compressed_size = zip_header[8]
# ZIP local fixed header is 26 bytes, followed by the two length fields.
name_length, extra_length = struct.unpack_from('<HH', payload, 26)
start = 30 + name_length + extra_length
decompressor = zlib.decompressobj(-15)
plain = decompressor.decompress(payload[start:start + compressed_size])
plain += decompressor.flush()
print('GOUT ZIP', {'compression': compression, 'declared_compressed_bytes': compressed_size, 'bytes_remaining_file': len(payload) - (start + compressed_size), 'end_of_central_directory_offset': payload.rfind(b'PK\x05\x06'), 'decompressed_bytes': len(plain), 'gzip_crc_pass_unused': None, 'conclusion': 'No end-of-central-directory; cannot validate ZIP. Exclude regardless of content.'})
