from pathlib import Path

ROOT = Path('/app')
RAW = ROOT / 'data' / 'raw'
PROCESSED = ROOT / 'data' / 'processed'
TABLES = ROOT / 'analysis' / 'tables'
FIGURES = ROOT / 'analysis' / 'figures'
LOGS = ROOT / 'analysis' / 'logs'

for directory in (PROCESSED, TABLES, FIGURES, LOGS):
    directory.mkdir(parents=True, exist_ok=True)

ISG = [
    'IFI6', 'IFI27', 'IFI35', 'IFI44', 'IFI44L', 'IFIT1', 'IFIT2', 'IFIT3',
    'IFITM1', 'IFITM3', 'ISG15', 'MX1', 'MX2', 'OAS1', 'OAS2', 'OAS3',
    'OASL', 'RSAD2', 'IFI6', 'IFITM1',
]
ISG = list(dict.fromkeys(ISG))

JAK_STAT = ['TYK2', 'JAK1', 'STAT1', 'STAT2', 'IRF7', 'IRF9', 'IFNAR1', 'IFNAR2', 'USP18']
IFN_LIGAND = ['IFNA1', 'IFNA2', 'IFNA4', 'IFNA5', 'IFNA7', 'IFNA8', 'IFNA14', 'IFNA17', 'IFNB1', 'IFNL1']
NEURONAL = ['MAP2', 'RBFOX3', 'SYN1', 'SNAP25', 'CAMK2A', 'CAMK2B', 'GRIN1', 'GAD1']
HOUSEKEEPING = ['ACTB', 'GAPDH', 'PPIA', 'RPLP0', 'TBP', 'UBC']
OTHER_IMMUNE = ['IL6', 'TNF', 'C1QA', 'C1QB', 'C1QC', 'TYROBP', 'CST3', 'PTPRC']

GENE_SETS = {
    'core_isg': ISG,
    'jak_stat_type_i_ifn': JAK_STAT,
    'ifn_ligands': IFN_LIGAND,
    'neuronal_negative': NEURONAL,
    'housekeeping_negative': HOUSEKEEPING,
    'other_immune': OTHER_IMMUNE,
}

