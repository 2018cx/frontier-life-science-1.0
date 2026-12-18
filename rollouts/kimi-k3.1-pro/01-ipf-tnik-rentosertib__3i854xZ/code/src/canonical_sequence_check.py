import json
import gemmi

def check():
 u=json.load(open('analysis/data/uniprot_Q9UKE5.json'))['sequence']['value'][9:312]
 doc=gemmi.cif.read('analysis/data/pdb/8ZML.cif')[0]
 s=doc.get_mmcif_category('_struct_ref.')['pdbx_seq_one_letter_code'][0].replace('\n','')
 return {'exact_sequence_match':u==s,'uniprot_residues':[10,312],'pdb_auth_offset':0,'Cys108_is_C':u[98]=='C','Cys117_identity':json.load(open('analysis/data/uniprot_Q9UKE5.json'))['sequence']['value'][116]}
if __name__=='__main__':print(check())
