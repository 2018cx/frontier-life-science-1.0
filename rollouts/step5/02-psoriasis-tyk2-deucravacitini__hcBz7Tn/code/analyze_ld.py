from pathlib import Path
import json

import numpy as np
import pandas as pd
import pysam
from scipy.stats import norm

ROOT = Path('/app/analysis')
VCF_URL = 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr19.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
INDEX_GRCH37 = 10463118
INDEX_RSID = 'rs34536443'


def dosage(record, sample_indices, samples):
    values = []
    for sample_index in sample_indices:
        genotype = record.samples[samples[sample_index]].get('GT')
        if genotype is None or any(allele is None for allele in genotype):
            values.append(np.nan)
        else:
            values.append(float(sum(genotype)))
    return np.asarray(values)


def main():
    panel = pd.read_csv(ROOT / '1000g_phase3_panel.tsv', sep='\t')
    variant_file = pysam.VariantFile(VCF_URL)
    samples = list(variant_file.header.samples)
    panel = panel.set_index('sample').loc[samples].reset_index()
    populations = {
        'ALL': np.arange(len(samples)),
        'EUR': np.flatnonzero(panel.super_pop.to_numpy() == 'EUR'),
        'FIN': np.flatnonzero(panel['pop'].to_numpy() == 'FIN'),
        'NFE': np.flatnonzero(panel.super_pop.to_numpy() == 'EUR'),
    }
    records = []
    index_record = None
    for record in variant_file.fetch('19', 10445000, 10480000):
        if len(record.ref) != 1 or record.alts is None or len(record.alts) != 1 or len(record.alts[0]) != 1:
            continue
        if record.ref not in {'A', 'C', 'G', 'T'} or record.alts[0] not in {'A', 'C', 'G', 'T'}:
            continue
        if 'PASS' not in list(record.filter):
            continue
        records.append(record)
        if record.pos == INDEX_GRCH37 and record.ref == 'G' and record.alts[0] == 'C':
            index_record = record
    if index_record is None:
        raise RuntimeError('Index variant not found')
    print('1000G SNPs in region:', len(records), 'index:', index_record.pos, index_record.id)
    rows = []
    for population, indices in populations.items():
        index_dosage = dosage(index_record, indices, samples)
        population_rows = []
        for record in records:
            values = dosage(record, indices, samples)
            valid = np.isfinite(index_dosage) & np.isfinite(values)
            if valid.sum() < 20 or np.var(values[valid]) == 0:
                continue
            correlation = float(np.corrcoef(index_dosage[valid], values[valid])[0, 1])
            frequency = float(np.mean(values[valid]) / 2)
            population_rows.append({
                'population': population,
                'pos_GRCh37': record.pos,
                'rsid': record.id,
                'ref': record.ref,
                'alt': record.alts[0],
                'r2_with_rs34536443': correlation ** 2,
                'r_with_rs34536443': correlation,
                'alt_AF_1000G': frequency,
                'n_nonmissing': int(valid.sum()),
            })
        population_table = pd.DataFrame(population_rows).sort_values('r2_with_rs34536443', ascending=False)
        population_table.to_csv(ROOT / f'1000G_LD_{population}_rs34536443.tsv', sep='\t', index=False)
        rows.append(population_table)
        print('\n', population, 'n=', len(indices), 'top LD:')
        print(population_table.head(20).to_string(index=False))
    combined = pd.concat(rows, ignore_index=True)
    combined.to_csv(ROOT / '1000G_LD_all_populations.tsv', sep='\t', index=False)

    finngen = pd.read_csv(ROOT / 'finn_gen_r11_psoriasis_region.tsv', sep='\t')
    finngen['rsid'] = finngen.rsids.fillna('').str.split(',').str[0]
    for population in ['EUR', 'FIN', 'NFE']:
        table = pd.read_csv(ROOT / f'1000G_LD_{population}_rs34536443.tsv', sep='\t')
        table['pos_GRCh38'] = table.pos_GRCh37 - 110676
        merged = table.merge(finngen[['pos', 'rsid', 'ref', 'alt', 'pval', 'beta', 'sebeta']], left_on='pos_GRCh38', right_on='pos', how='inner', suffixes=('_1000G', '_FinnGen'))
        merged.to_csv(ROOT / f'LD_FinnGen_overlap_{population}.tsv', sep='\t', index=False)
        print('\nFinnGen overlap', population, len(merged))
        print(merged.sort_values('pval').head(20).to_string(index=False))

    eur = pd.read_csv(ROOT / '1000G_LD_EUR_rs34536443.tsv', sep='\t')
    fin = pd.read_csv(ROOT / '1000G_LD_FIN_rs34536443.tsv', sep='\t')
    index_row = finngen[finngen.rsid == INDEX_RSID].iloc[0]
    for population, table in [('EUR', eur), ('FIN', fin)]:
        table = table.copy()
        table['pos_GRCh38'] = table.pos_GRCh37 - 110676
        table = table.drop(columns=['rsid'])
        candidates = table.merge(finngen[['pos', 'rsid', 'pval', 'beta', 'sebeta']], left_on='pos_GRCh38', right_on='pos', how='inner')
        candidates = candidates[(candidates.pval < 1e-6) & (candidates.pos != 10352442)].sort_values('pval').head(20)
        conditional_rows = []
        for _, candidate in candidates.iterrows():
            correlation = float(candidate.r_with_rs34536443)
            if abs(correlation) >= 0.999999:
                continue
            conditional_beta = float(index_row.beta - correlation * candidate.beta)
            conditional_se = float(index_row.sebeta * np.sqrt(1 - correlation ** 2))
            conditional_z = conditional_beta / conditional_se
            conditional_rows.append({
                'population': population,
                'index_rsid': INDEX_RSID,
                'conditioning_rsid': candidate.rsid,
                'r': correlation,
                'r2': correlation ** 2,
                'proxy_pval': float(candidate.pval),
                'conditional_beta': conditional_beta,
                'conditional_se': conditional_se,
                'conditional_pval': float(2 * norm.sf(abs(conditional_z))),
            })
        conditional = pd.DataFrame(conditional_rows)
        conditional.to_csv(ROOT / f'pairwise_conditional_{population}.tsv', sep='\t', index=False)
        print('\nApproximate pairwise conditional analysis', population)
        print(conditional.to_string(index=False))

        selected_rsids = conditional.conditioning_rsid.head(8).tolist()
        selected_positions = [10352442] + [int(finngen.loc[finngen.rsid == rsid, 'pos'].iloc[0]) for rsid in selected_rsids]
        selected_records = []
        for position in selected_positions:
            position_grch37 = position + 110676
            selected_records.append(next(record for record in records if record.pos == position_grch37))
        dosage_matrix = np.column_stack([dosage(record, populations[population], samples) for record in selected_records])
        valid = np.isfinite(dosage_matrix).all(axis=1)
        correlation_matrix = np.corrcoef(dosage_matrix[valid], rowvar=False)
        proxy_correlation = correlation_matrix[1:, 1:]
        index_correlation = correlation_matrix[0, 1:]
        solved_correlation = np.linalg.pinv(proxy_correlation).dot(index_correlation)
        residual_variance = float(1 - index_correlation.dot(solved_correlation))
        selected_betas = np.array([float(finngen.loc[finngen.pos == position, 'beta'].iloc[0]) for position in selected_positions])
        conditional_beta_joint = float(selected_betas[0] - index_correlation.dot(np.linalg.pinv(proxy_correlation).dot(selected_betas[1:])))
        conditional_se_joint = float(float(index_row.sebeta) * np.sqrt(max(residual_variance, 1e-12)))
        conditional_z_joint = conditional_beta_joint / conditional_se_joint
        joint_result = {
            'population': population,
            'conditioning_rsids': selected_rsids,
            'residual_genotype_variance': residual_variance,
            'conditional_beta': conditional_beta_joint,
            'conditional_se': conditional_se_joint,
            'conditional_pval': float(2 * norm.sf(abs(conditional_z_joint))),
        }
        (ROOT / f'joint_conditional_{population}.json').write_text(json.dumps(joint_result, indent=2) + '\n')
        pd.DataFrame(correlation_matrix, index=['rs34536443'] + selected_rsids, columns=['rs34536443'] + selected_rsids).to_csv(ROOT / f'joint_conditional_LD_{population}.tsv', sep='\t')
        print('\nJoint approximate conditional analysis', population, json.dumps(joint_result, indent=2))


if __name__ == '__main__':
    main()
