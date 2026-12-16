from Bio.PDB import PDBParser,PDBIO,Select
for pdb,chain in [('4WSQ','A'),('4W9X','A'),('6WTO','A')]:
 p=PDBParser(QUIET=True).get_structure('x',f'/app/analysis/data/{pdb}.pdb')
 class Prot(Select):
  def accept_residue(self,r):return r.id[0]==' ' and r.get_parent().id==chain
  def accept_atom(self,a):return a.altloc in (' ','A')
 io=PDBIO();io.set_structure(p);io.save(f'/app/analysis/data/{pdb}_{chain}_protein.pdb',Prot())
 # extract named ligand as coordinates only
 ligs={'4WSQ':('KSA','A',405),'4W9X':('3JW','A',403),'6WTO':('3JW','A',1203)}
 res,ch,n=ligs[pdb]
 class Lig(Select):
  def accept_residue(self,r):return r.id[0].strip()==res and r.get_parent().id==ch and r.id[1]==n
  def accept_atom(self,a):return True
 io.save(f'/app/analysis/data/{pdb}_ligand.pdb',Lig())
