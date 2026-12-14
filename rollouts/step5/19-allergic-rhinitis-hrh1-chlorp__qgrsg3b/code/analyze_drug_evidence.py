import json
import math
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors


out = Path('/app/analysis')
out.mkdir(exist_ok=True)

chebi = json.loads((out / 'chebi_52010_term.json').read_text())
structure = chebi['default_structure']
chemical = chebi['chemical_data']
smiles = structure['smiles']
mol = Chem.MolFromSmiles(smiles)
identity = {
    'name': chebi['name'],
    'chebi_id': f"CHEBI:{chebi['id']}",
    'smiles': smiles,
    'formula_chebi': chemical['formula'],
    'formula_rdkit': rdMolDescriptors.CalcMolFormula(mol),
    'average_mass_chebi_g_mol': float(chemical['mass']),
    'average_mass_rdkit_g_mol': float(Descriptors.MolWt(mol)),
    'monoisotopic_mass_chebi_g_mol': float(chemical['monoisotopic_mass']),
    'monoisotopic_mass_rdkit_g_mol': float(Descriptors.ExactMolWt(mol)),
    'inchi_chebi': structure['standard_inchi'],
    'inchi_rdkit': Chem.MolToInchi(mol),
    'inchikey_chebi': structure['standard_inchi_key'],
    'inchikey_rdkit': Chem.MolToInchiKey(mol),
}
identity['formula_match'] = identity['formula_chebi'] == identity['formula_rdkit']
identity['inchikey_match'] = identity['inchikey_chebi'] == identity['inchikey_rdkit']
identity['average_mass_difference_g_mol'] = identity['average_mass_rdkit_g_mol'] - identity['average_mass_chebi_g_mol']

schild_rows = []
for compound, pA2, ci_low, ci_high, n, slope, slope_sd in [
    ('(+)-chlorpheniramine', 9.02, 8.89, 9.15, 7, 1.42, 0.47),
    ('(-)-chlorpheniramine', 7.11, 6.95, 7.26, 9, 0.97, 0.44),
]:
    kb = 10 ** (-pA2)
    schild_rows.append({
        'study': 'Nicholson et al. 1991',
        'doi': '10.1111/j.1476-5381.1991.tb12418.x',
        'table': 'Table 3',
        'system': 'guinea-pig ileum; histamine contraction; Schild analysis',
        'compound': compound,
        'pA2': pA2,
        'pA2_ci_low': ci_low,
        'pA2_ci_high': ci_high,
        'n': n,
        'schild_slope': slope,
        'schild_slope_sd': slope_sd,
        'calculated_KB_M': kb,
        'calculated_KB_nM': kb * 1e9,
        'calculated_KB_ci_low_nM': 10 ** (-ci_high) * 1e9,
        'calculated_KB_ci_high_nM': 10 ** (-ci_low) * 1e9,
    })
schild = pd.DataFrame(schild_rows)
schild_plus = schild[schild.compound == '(+)-chlorpheniramine'].iloc[0]
schild_minus = schild[schild.compound == '(-)-chlorpheniramine'].iloc[0]
schild_stereo_ratio = float(schild_minus['calculated_KB_nM'] / schild_plus['calculated_KB_nM'])

binding_rows = []
for species, compound, ic50, kd in [
    ('guinea-pig', 'mepyramine', 1.8e-9, 8.3e-10),
    ('guinea-pig', '(+)-chlorpheniramine', 1.8e-9, 8.3e-10),
    ('guinea-pig', '(-)-chlorpheniramine', 4.4e-7, 2.0e-7),
    ('rat', 'mepyramine', 1.0e-8, 9.1e-9),
    ('rat', '(+)-chlorpheniramine', 1.0e-8, 9.1e-9),
    ('rat', '(-)-chlorpheniramine', 5.5e-7, 5.0e-7),
]:
    binding_rows.append({
        'study': 'Hill & Young 1980',
        'doi': '10.1111/j.1476-5381.1980.tb10861.x',
        'table': 'Table 1',
        'system': 'brain membranes; competition with 1 nM [3H]mepyramine',
        'species': species,
        'compound': compound,
        'IC50_M': ic50,
        'IC50_nM': ic50 * 1e9,
        'apparent_Kd_M': kd,
        'apparent_Kd_nM': kd * 1e9,
    })
binding = pd.DataFrame(binding_rows)
binding_stereo_ratios = {}
for species in ['guinea-pig', 'rat']:
    subset = binding[binding.species == species].set_index('compound')
    binding_stereo_ratios[species] = {
        'IC50_minus_over_plus': float(subset.loc['(-)-chlorpheniramine', 'IC50_nM'] / subset.loc['(+)-chlorpheniramine', 'IC50_nM']),
        'Kd_minus_over_plus': float(subset.loc['(-)-chlorpheniramine', 'apparent_Kd_nM'] / subset.loc['(+)-chlorpheniramine', 'apparent_Kd_nM']),
    }

function_rows = []
for compound, ic50, ic50_se, kd, kd_se, n in [
    ('mepyramine', 2.9, 0.6, 0.36, 0.08, 4),
    ('(+)-chlorpheniramine', 9.9, 2.3, 1.22, 0.29, 4),
    ('(-)-chlorpheniramine', 10000.0, math.nan, 10000.0, math.nan, 4),
    ('promethazine', 2.7, 0.8, 0.33, 0.10, 5),
]:
    function_rows.append({
        'study': 'White, Dickenson & Hill 1993',
        'doi': '10.1111/j.1476-5381.1993.tb13462.x',
        'table': 'Table 1',
        'system': 'DDT1MF-2 hamster smooth-muscle cells; histamine-stimulated inositol phosphate accumulation',
        'compound': compound,
        'n': n,
        'IC50_nM': ic50,
        'IC50_SE_nM': ic50_se,
        'IC50_lower_bound': compound.startswith('(-)'),
        'apparent_Kd_nM': kd,
        'apparent_Kd_SE_nM': kd_se,
        'apparent_Kd_lower_bound': compound.startswith('(-)'),
    })
function = pd.DataFrame(function_rows)
functional_stereo_ratio_lower_bound_IC50 = float(10000.0 / function.loc[function.compound == '(+)-chlorpheniramine', 'IC50_nM'].iloc[0])
functional_stereo_ratio_lower_bound_Kd = float(10000.0 / function.loc[function.compound == '(+)-chlorpheniramine', 'apparent_Kd_nM'].iloc[0])

mass = identity['average_mass_chebi_g_mol']
ng_ml_to_nm = 1e-6 / mass * 1e9
pk_rows = []
for phase, s_mean, s_se, r_mean, r_se in [
    ('I_no_quinidine', 12.55, 1.51, 5.38, 0.44),
    ('II_quinidine', 13.94, 1.51, 5.78, 0.69),
]:
    s_nm = s_mean * ng_ml_to_nm
    r_nm = r_mean * ng_ml_to_nm
    pk_rows.append({
        'study': 'Yasuda et al. 2002',
        'doi': '10.1046/j.1365-2125.2002.01578.x',
        'table': 'Table 1',
        'system': 'human extensive CYP2D6 metabolizers; single 8 mg oral racemic chlorpheniramine',
        'n': 6,
        'phase': phase,
        'S_plus_Cmax_ng_ml': s_mean,
        'S_plus_Cmax_SE_ng_ml': s_se,
        'R_minus_Cmax_ng_ml': r_mean,
        'R_minus_Cmax_SE_ng_ml': r_se,
        'S_plus_Cmax_nM': s_nm,
        'S_plus_Cmax_SE_nM': s_se * ng_ml_to_nm,
        'R_minus_Cmax_nM': r_nm,
        'R_minus_Cmax_SE_nM': r_se * ng_ml_to_nm,
        'total_Cmax_nM_sum_of_means': s_nm + r_nm,
        'S_to_R_Cmax_ratio': s_nm / r_nm,
    })
pk = pd.DataFrame(pk_rows)
reference_constants_nM = {
    'Hill_1980_guinea_pig_plus_Kd': 0.83,
    'Nicholson_1991_guinea_pig_ileum_plus_KB': float(schild_plus['calculated_KB_nM']),
    'White_1993_hamster_cell_plus_Kd': 1.22,
    'Hill_1980_guinea_pig_plus_IC50': 1.8,
}
exposure_ratios = []
for _, row in pk.iterrows():
    for reference, value in reference_constants_nM.items():
        exposure_ratios.append({
            'phase': row['phase'],
            'analyte': 'S-(+)-chlorpheniramine Cmax',
            'reference': reference,
            'reference_nM': value,
            'Cmax_nM': row['S_plus_Cmax_nM'],
            'Cmax_over_reference': row['S_plus_Cmax_nM'] / value,
        })
        exposure_ratios.append({
            'phase': row['phase'],
            'analyte': 'sum of enantiomer Cmax means',
            'reference': reference,
            'reference_nM': value,
            'Cmax_nM': row['total_Cmax_nM_sum_of_means'],
            'Cmax_over_reference': row['total_Cmax_nM_sum_of_means'] / value,
        })
exposure_ratios = pd.DataFrame(exposure_ratios)

occupancy = {
    'study': 'Yasuda et al. 2002',
    'doi': '10.1046/j.1365-2125.2002.01578.x',
    'system': 'human plasma from extensive CYP2D6 metabolizers; H1 occupancy assay using guinea-pig lung membranes',
    'n': 6,
    'dose': '8 mg oral racemic chlorpheniramine',
    'radioligand': '[3H]mepyramine',
    'radioligand_nM': 4.5,
    'nonspecific_binding_triprolidine_mM': 2.0,
    'plasma_fraction_of_assay': 'two-thirds volume',
    'technical_replicates': 3,
    'Kd_in_plasma_nM': 1.43,
    'AUC_0_60h_phase_I_percent_h': 2210,
    'AUC_0_60h_phase_I_SE_percent_h': 600,
    'AUC_0_60h_phase_II_percent_h': 3782,
    'AUC_0_60h_phase_II_SE_percent_h': 314,
    'reported_mean_difference_I_minus_II_percent_h': -1572,
    'reported_difference_95CI_low_percent_h': -3274,
    'reported_difference_95CI_high_percent_h': 130,
    'reported_p_value': 0.06,
}
occupancy['calculated_I_minus_II_percent_h'] = occupancy['AUC_0_60h_phase_I_percent_h'] - occupancy['AUC_0_60h_phase_II_percent_h']
occupancy['calculated_II_minus_I_percent_h'] = occupancy['AUC_0_60h_phase_II_percent_h'] - occupancy['AUC_0_60h_phase_I_percent_h']
occupancy['calculated_percent_increase_II_vs_I'] = (occupancy['AUC_0_60h_phase_II_percent_h'] / occupancy['AUC_0_60h_phase_I_percent_h'] - 1) * 100

summary = {
    'identity': identity,
    'schild_stereoselectivity_KB_minus_over_plus': schild_stereo_ratio,
    'binding_stereoselectivity': binding_stereo_ratios,
    'functional_stereoselectivity_lower_bounds': {
        'IC50_minus_over_plus': functional_stereo_ratio_lower_bound_IC50,
        'Kd_minus_over_plus': functional_stereo_ratio_lower_bound_Kd,
    },
    'ng_ml_to_nM_factor': ng_ml_to_nm,
    'reference_constants_nM': reference_constants_nM,
    'occupancy': occupancy,
}

schild.to_csv(out / 'drug_schild_calculations.csv', index=False)
binding.to_csv(out / 'drug_binding_primary_table.csv', index=False)
function.to_csv(out / 'drug_functional_primary_table.csv', index=False)
pk.to_csv(out / 'drug_pk_conversions.csv', index=False)
exposure_ratios.to_csv(out / 'drug_exposure_ratios.csv', index=False)
(out / 'drug_evidence_summary.json').write_text(json.dumps(summary, indent=2) + '\n')

print('IDENTITY')
print(json.dumps(identity, indent=2))
print('\nSCHILD FUNCTIONAL ANTAGONISM')
print(schild.to_string(index=False))
print('KB(-)/(+):', schild_stereo_ratio)
print('\nDIRECT BINDING')
print(binding.to_string(index=False))
print('Stereoselectivity:', json.dumps(binding_stereo_ratios, indent=2))
print('\nCELLULAR FUNCTION')
print(function.to_string(index=False))
print('Lower-bound stereoselectivity:', summary['functional_stereoselectivity_lower_bounds'])
print('\nHUMAN PK CONVERSIONS')
print('ng/mL to nM factor:', ng_ml_to_nm)
print(pk.to_string(index=False))
print('\nEXPOSURE RATIOS TO ACTIVE-ENANTIOMER REFERENCES')
print(exposure_ratios.to_string(index=False))
print('\nHUMAN-PLASMA OCCUPANCY ASSAY')
print(json.dumps(occupancy, indent=2))
