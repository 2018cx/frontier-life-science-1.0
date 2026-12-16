from concurrent.futures import ThreadPoolExecutor
from download import dl

fig = 'https://ndownloader.figshare.com/files/'
geo = 'https://ftp.ncbi.nlm.nih.gov/geo/'
clinical = 'https://clinicaltrials.gov/api/v2/studies/'
api = 'https://www.cbioportal.org/api/'
base = 'skcm_tcga_pan_can_atlas_2018'
media = 'https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/' + base
urls = {'Model.csv':fig+'46489732', 'Effect.csv':fig+'46489063', 'Mutations.csv':fig+'46500367',
        'PRISM.csv':fig+'20237757', 'prism_secondary_treatment.csv':fig+'20237763', 'prism_cell.csv':fig+'20237769',
        'kinobeads_vem_measurements.csv':'https://ftp.ebi.ac.uk/pride/data/archive/2017/12/PXD005336/Vemurafenib_supplement_final.csv?download=1',
        'samples.json':api+'sample-lists/'+base+'_sequenced/sample-ids',
        'data_clinical_sample.txt':media+'/data_clinical_sample.txt',
        'chem.cif':'https://files.rcsb.org/ligands/download/032.cif',
        'uni':'https://rest.uniprot.org/uniprotkb/P15056.fasta',
        'pubchem':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/42611257/property/MolecularFormula,InChIKey/JSON',
        'melanocyte_counts.gz':'https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE255546&format=file&file=GSE255546%5FTongetal%5Fgene%5Fcount%5Ftable%2Ecsv%2Egz',
        'melanocyte_samples.txt':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE255546&targ=gsm&form=text&view=brief'}
for code in ['NCT01006980', 'NCT00405587']:
    urls[code+'.json'] = clinical+code
for acc in ['GSE20051', 'GSE24862', 'GSE42872', 'GSE31534', 'GSE99898', 'GSE50509']:
    urls[acc+'.gz'] = f'{geo}series/{acc[:-3]}nnn/{acc}/matrix/{acc}_series_matrix.txt.gz'
for acc in ['GPL571', 'GPL6244', 'GPL570', 'GPL10558']:
    urls[acc+'.gz'] = f'{geo}platforms/{acc[:-3]}nnn/{acc}/annot/{acc}.annot.gz'
for code in ['3og7', '4rzv', '5hes', '6u2g']:
    urls[code.upper()+'.cif'] = f'https://files.rcsb.org/download/{code.upper()}.cif'
    if code != '6u2g':
        urls[code+'_validation.xml.gz'] = f'https://files.rcsb.org/pub/pdb/validation_reports/{code[1:3]}/{code}/{code}_validation.xml.gz'
if __name__ == '__main__':
    with ThreadPoolExecutor(max_workers=12) as executor:
        list(executor.map(dl, urls.items()))
