import json
import pathlib

import gemmi
from Bio import SeqIO
from Bio.Align import PairwiseAligner

ROOT = pathlib.Path('/app/analysis')
RAW = ROOT / 'raw'
RESULTS = ROOT / 'results'
PDB_IDS = ['8PKG', '8PKE', '8PKF', '9HX3', '8G9R', '8GBR', '9PX9', '9BZS', '9D21', '9NNN']


def coordinate_chains(structure, mature):
    chains = []
    for chain in structure[0]:
        residues = [residue for residue in chain if residue.het_flag == 'A']
        if not residues:
            continue
        matches = 0
        compared = 0
        mismatches = []
        for residue in residues:
            position = residue.seqid.num
            if not 1 <= position <= len(mature):
                continue
            observed = gemmi.find_tabulated_residue(residue.name).one_letter_code.upper()
            reference = mature[position - 1]
            compared += 1
            if observed == reference:
                matches += 1
            else:
                mismatches.append({'mature_position': position,
                                   'precursor_position': position + 20,
                                   'reference': reference, 'observed': observed,
                                   'residue_name': residue.name})
        chains.append({
            'chain': chain.name, 'n_residues': len(residues),
            'first_residue': residues[0].seqid.num, 'last_residue': residues[-1].seqid.num,
            'compared_residues': compared, 'matches': matches,
            'identity_over_compared': matches / compared if compared else None,
            'mismatches': mismatches,
        })
    return chains


def main():
    precursor = str(next(SeqIO.parse(RAW / 'uniprot_P02766.fasta', 'fasta')).seq)
    mature = precursor[20:]
    aligner = PairwiseAligner()
    aligner.mode = 'local'
    aligner.match_score = 2
    aligner.mismatch_score = -3
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1
    summary = {}
    for pdb_id in PDB_IDS:
        structure = gemmi.read_structure(str(RAW / f'pdb_{pdb_id}.cif'))
        entities = []
        for entity in structure.entities:
            if entity.entity_type.name != 'Polymer':
                continue
            sequence = ''.join(gemmi.find_tabulated_residue(residue).one_letter_code.upper()
                               for residue in entity.full_sequence)
            alignment = aligner.align(mature, sequence)[0]
            aligned = alignment.aligned
            mismatches = []
            matches = 0
            for target_block, query_block in zip(aligned[0], aligned[1]):
                for target_index, query_index in zip(range(*target_block), range(*query_block)):
                    reference = mature[target_index]
                    observed = sequence[query_index]
                    if reference == observed:
                        matches += 1
                    else:
                        mismatches.append({'mature_position': target_index + 1,
                                           'precursor_position': target_index + 21,
                                           'reference': reference, 'observed': observed})
            entities.append({
                'entity': entity.name, 'sequence_length': len(sequence),
                'sequence': sequence, 'alignment_score': float(alignment.score),
                'aligned_blocks_target_mature': [[int(value) for value in block] for block in aligned[0]],
                'aligned_blocks_query': [[int(value) for value in block] for block in aligned[1]],
                'matches': matches, 'identity_over_aligned': matches / (matches + len(mismatches)),
                'mismatches': mismatches,
                'contains_signal_peptide': sequence.startswith(precursor[:20]),
            })
        summary[pdb_id] = {'polymer_entities': entities,
                           'coordinate_chains': coordinate_chains(structure, mature)}
    (RESULTS / 'fibril_sequence_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
