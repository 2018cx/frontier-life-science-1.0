import json
from pathlib import Path

import gemmi
from Bio import Align

PDB = Path('/app/data/pdb')
OUT = Path('/app/analysis/outputs/structure')
fasta = (PDB / 'ABL1_P00519.fasta').read_text().splitlines()
reference = ''.join(fasta[1:]).upper()[219:520]
aligner = Align.PairwiseAligner()
aligner.mode = 'local'
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -5
aligner.extend_gap_score = -0.5
rows = []
for entry_id in ['1IEP', '1OPJ', '2HYY', '2G2I', '2GQG']:
    structure = gemmi.read_structure(str(PDB / f'{entry_id}.cif'))
    for chain in structure[0]:
        residues = [r for r in chain if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
        if not residues:
            continue
        query = ''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in residues)
        alignment = aligner.align(reference, query)[0]
        aligned = alignment.aligned
        matches = mismatches = 0
        mismatch_positions = []
        for block_index in range(aligned.shape[1]):
            ref_start, ref_end = map(int, aligned[0, block_index])
            query_start, query_end = map(int, aligned[1, block_index])
            for offset in range(min(ref_end - ref_start, query_end - query_start)):
                ref_aa = reference[ref_start + offset]
                query_aa = query[query_start + offset]
                if ref_aa == query_aa:
                    matches += 1
                else:
                    mismatches += 1
                    mismatch_positions.append({'uniprot_position': 220 + ref_start + offset, 'reference': ref_aa, 'pdb': query_aa})
        rows.append({
            'pdb_id': entry_id,
            'chain': chain.name,
            'aligned_amino_acids': matches + mismatches,
            'identical_amino_acids': matches,
            'mismatches': mismatches,
            'identity_fraction': matches / (matches + mismatches),
            'mismatch_positions': mismatch_positions,
        })
(OUT / 'sequence_identity.json').write_text(json.dumps(rows, indent=2))
print(json.dumps(rows, indent=2))
