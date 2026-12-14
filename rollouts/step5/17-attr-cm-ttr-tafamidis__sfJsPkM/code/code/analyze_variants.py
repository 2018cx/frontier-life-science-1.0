import collections
import json
import pathlib
import re

import gemmi
import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = pathlib.Path('/app/analysis')
RAW = ROOT / 'raw'
RESULTS = ROOT / 'results'


def canonical(record):
    matches = [item for item in record.get('transcript_consequences', [])
               if item.get('transcript_id') == 'ENST00000237014'
               and item.get('variant_allele') == record['allele_string'].split('/')[-1]]
    return matches[0] if matches else {}


def load_vep(pattern):
    records = []
    for path in sorted(RAW.glob(pattern)):
        records.extend(json.loads(path.read_text()))
    return records


def annotation_row(record):
    item = canonical(record)
    if 'input' in record:
        fields = record['input'].split()
        chromosome, position, rsid, ref, alt = fields[:5]
    else:
        chromosome = record['seq_region_name']
        position = record['start']
        rsid = record['id']
        ref, alt = record['allele_string'].split('/')
    amino_acids = item.get('amino_acids', '')
    protein_start = item.get('protein_start')
    mature_start = protein_start - 20 if protein_start else None
    mature_hgvs = None
    if amino_acids and '/' in amino_acids and mature_start:
        mature_hgvs = f"{amino_acids.split('/')[0]}{mature_start}{amino_acids.split('/')[1]}"
    allele_terms = set()
    for colocated in record.get('colocated_variants', []):
        for entry in str(colocated.get('clin_sig_allele', '')).split(';'):
            if ':' in entry:
                allele, term = entry.split(':', 1)
                if allele == alt:
                    allele_terms.add(term.replace('_', ' '))
    return {
        'variant_key': f'{chromosome}-{position}-{ref}-{alt}',
        'chromosome': chromosome, 'position': int(position), 'rsid': rsid,
        'ref': ref, 'alt': alt, 'consequence': '|'.join(item.get('consequence_terms', [])),
        'hgvsc': item.get('hgvsc'), 'hgvsp': item.get('hgvsp'),
        'protein_start': protein_start, 'mature_start': mature_start,
        'amino_acids': amino_acids, 'mature_hgvs': mature_hgvs,
        'sift_prediction': item.get('sift_prediction'), 'sift_score': item.get('sift_score'),
        'polyphen_prediction': item.get('polyphen_prediction'),
        'polyphen_score': item.get('polyphen_score'),
        'allele_clinical_significance': '|'.join(sorted(allele_terms)),
    }


def interface_residues():
    structure = gemmi.read_structure(str(RAW / 'pdb_4TLT.cif'))
    assembly = gemmi.make_assembly(structure.assemblies[0], structure[0],
                                   gemmi.HowToNameCopiedChain.AddNumber)
    chains = {}
    for chain in assembly:
        atoms = []
        residue_numbers = []
        for residue in chain:
            if residue.het_flag == 'A' and residue.name not in {'HOH'}:
                for atom in residue:
                    if atom.element.name not in {'H', 'D'}:
                        atoms.append([atom.pos.x, atom.pos.y, atom.pos.z])
                        residue_numbers.append(residue.seqid.num)
        if atoms:
            chains[chain.name] = (np.asarray(atoms), residue_numbers)
    interface = set()
    pair_counts = {}
    names = sorted(chains)
    for index, first in enumerate(names):
        for second in names[index + 1:]:
            first_coords, first_residues = chains[first]
            second_coords, second_residues = chains[second]
            neighbors = cKDTree(first_coords).query_ball_tree(cKDTree(second_coords), 5.0)
            contacts = [(first_residues[i], second_residues[j])
                        for i, matches in enumerate(neighbors) for j in matches]
            if contacts:
                pair_counts[f'{first}-{second}'] = len(contacts)
                interface.update(number for number, _ in contacts)
                interface.update(number for _, number in contacts)
    return assembly, sorted(interface), pair_counts


def main():
    sequence = str(next(SeqIO.parse(RAW / 'uniprot_P02766.fasta', 'fasta')).seq)
    joint = {item['variant_id']: item['joint']
             for item in json.loads((RAW / 'gnomad_joint.json').read_text())['data']['gene']['variants']}

    gnomad_rows = [annotation_row(record) for record in load_vep('vep_gnomad_[0-9]*.json')]
    gnomad = pd.DataFrame(gnomad_rows)
    gnomad['gnomad_ac'] = gnomad['variant_key'].map(lambda key: joint.get(key, {}).get('ac'))
    gnomad['gnomad_an'] = gnomad['variant_key'].map(lambda key: joint.get(key, {}).get('an'))
    gnomad['gnomad_af'] = gnomad['gnomad_ac'] / gnomad['gnomad_an']
    gnomad.to_csv(RESULTS / 'gnomad_ttr_annotated.tsv', sep='\t', index=False)

    overlap = json.loads((RAW / 'ensembl_overlap.txt').read_text())
    significance = {item['id']: item.get('clinical_significance', []) for item in overlap}
    key_to_rsid = {}
    for item in overlap:
        if len(item.get('alleles', [])) == 2:
            key_to_rsid[f"18-{item['start']}-{item['alleles'][0]}-{item['alleles'][1]}"] = item['id']
    clinvar = pd.DataFrame([annotation_row(record) for record in load_vep('vep_clinvar_[0-9]*.json')])
    clinvar['clinical_significance'] = clinvar['allele_clinical_significance'].where(
        clinvar['allele_clinical_significance'] != '',
        clinvar['rsid'].map(lambda value: '|'.join(significance.get(value, []))))
    def classify(value):
        terms = set(value.split('|'))
        if terms & {'pathogenic', 'likely pathogenic'}:
            return 'P/LP'
        if terms & {'benign', 'likely benign'}:
            return 'B/LB'
        return 'other'
    clinvar['pathogenic_class'] = clinvar['clinical_significance'].map(classify)
    clinvar = clinvar.merge(gnomad[['variant_key', 'gnomad_ac', 'gnomad_an', 'gnomad_af']],
                            on='variant_key', how='left')
    assembly, interface, pair_counts = interface_residues()
    clinvar['in_resolved_structure'] = clinvar['mature_start'].between(10, 124)
    clinvar['at_tetramer_interface'] = clinvar['mature_start'].isin(interface)
    clinvar.to_csv(RESULTS / 'clinvar_ttr_snv_annotated.tsv', sep='\t', index=False)

    missense = clinvar[(clinvar['consequence'] == 'missense_variant')
                       & clinvar['pathogenic_class'].isin(['P/LP', 'B/LB'])
                       & clinvar['in_resolved_structure']].copy()
    table = pd.crosstab(missense['pathogenic_class'], missense['at_tetramer_interface'])
    table = table.reindex(index=['P/LP', 'B/LB'], columns=[False, True], fill_value=0)
    fisher_p = fisher_exact(table.values).pvalue

    plp = clinvar[(clinvar['consequence'] == 'missense_variant') & (clinvar['pathogenic_class'] == 'P/LP')]
    blb = clinvar[(clinvar['consequence'] == 'missense_variant') & (clinvar['pathogenic_class'] == 'B/LB')]
    sift_p = mannwhitneyu(plp['sift_score'].dropna(), blb['sift_score'].dropna(), alternative='two-sided').pvalue
    polyphen_p = mannwhitneyu(plp['polyphen_score'].dropna(), blb['polyphen_score'].dropna(),
                              alternative='two-sided').pvalue

    population_rows = []
    for key, data in joint.items():
        for population in data.get('populations', []):
            if population['id']:
                population_rows.append({'variant_key': key, 'population': population['id'],
                                        'ac': population['ac'], 'an': population['an'],
                                        'af': population['ac'] / population['an']})
    pd.DataFrame(population_rows).to_csv(RESULTS / 'gnomad_ttr_population_frequencies.tsv', sep='\t', index=False)

    examples = {}
    for label in ['V30M', 'V122I']:
        matches = clinvar[clinvar['mature_hgvs'] == label]
        if len(matches):
            row = matches.iloc[0]
            populations = {item['population']: item for item in population_rows
                           if item['variant_key'] == row['variant_key']}
            examples[label] = {
                'variant_key': row['variant_key'], 'rsid': row['rsid'], 'hgvsp': row['hgvsp'],
                'mature_hgvs': row['mature_hgvs'], 'sift': row['sift_prediction'],
                'sift_score': row['sift_score'], 'polyphen': row['polyphen_prediction'],
                'polyphen_score': row['polyphen_score'], 'joint_af': row['gnomad_af'],
                'joint_ac': row['gnomad_ac'], 'joint_an': row['gnomad_an'],
                'population_af': {name: item['af'] for name, item in populations.items()},
                'at_tetramer_interface': bool(row['at_tetramer_interface']),
            }

    summary = {
        'uniprot_sequence_length': len(sequence), 'signal_peptide_length': 20,
        'gnomad_variant_alleles': len(gnomad),
        'gnomad_consequences': gnomad['consequence'].value_counts().to_dict(),
        'gnomad_missense_observed_ac_gt0': int(((gnomad['consequence'] == 'missense_variant')
                                                & (gnomad['gnomad_ac'] > 0)).sum()),
        'clinvar_snv_records': len(clinvar),
        'clinvar_significance_counts': collections.Counter(
            value for values in significance.values() for value in values),
        'clinvar_plp_missense': len(plp), 'clinvar_blb_missense': len(blb),
        'plp_missense_with_gnomad_af_le_1e_4': int((plp['gnomad_af'] <= 1e-4).sum()),
        'plp_missense_missing_gnomad': int(plp['gnomad_af'].isna().sum()),
        'blb_missense_with_gnomad_af_le_1e_4': int((blb['gnomad_af'] <= 1e-4).sum()),
        'sift_median_plp': float(plp['sift_score'].median()),
        'sift_median_blb': float(blb['sift_score'].median()), 'sift_mannwhitney_p': float(sift_p),
        'polyphen_median_plp': float(plp['polyphen_score'].median()),
        'polyphen_median_blb': float(blb['polyphen_score'].median()),
        'polyphen_mannwhitney_p': float(polyphen_p),
        'tetramer_interface_residues': interface, 'interface_atom_contact_counts': pair_counts,
        'interface_table_rows_PLP_BLB_columns_noninterface_interface': table.values.tolist(),
        'interface_fisher_p': float(fisher_p), 'examples': examples,
    }
    (RESULTS / 'variant_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
