import json
r=json.load(open("/app/analysis/out/structural_results.json"))
order=[("4ZAU","YY3"),("6JXT","YY3"),("6JWL","YY3"),("6JX0","YY3"),("6JX4","YY3"),
       ("7K1H","YY3"),("6LUD","YY3"),("9BY4","Q6K")]
print(f"{'entry':6s} {'lig':4s} {'chain':5s} {'res797':6s} {'hook':4s} {'min_dist':8s} {'covalent':9s} {'C8-C9':6s} pocket_instance")
rows=[]
for pdb,lig in order:
    for inst in r[pdb]["ligand_instances"]:
        pocket = (inst.get("min_hook_distance") or 99) < 10
        if not pocket: continue
        rows.append((pdb,lig,inst["chain"],inst.get("res797"),inst.get("hook_atom"),
                     inst.get("min_hook_distance"),inst.get("covalent_C_S_le2.1"),inst.get("C8_C9")))
        print(f"{pdb:6s} {lig:4s} {inst['chain']:5s} {str(inst.get('res797')):6s} {str(inst.get('hook_atom')):4s} "
              f"{str(inst.get('min_hook_distance')):8s} {str(inst.get('covalent_C_S_le2.1')):9s} {str(inst.get('C8_C9')):6s} yes")
# aggregate
cov=[x[5] for x in rows if x[6] is True]; non=[x[5] for x in rows if x[6] is False]
print("\nCovalent instances SG/OG-C9 distances:", cov)
print("Non-covalent instances distances:", non)
import numpy as np
print("median covalent:", round(float(np.median(cov)),3), "| min non-covalent:", min(non))
# number of solvent-excluded vs total YY3 copies per entry
for pdb,lig in order:
    n=len(r[pdb]["ligand_instances"]); npk=sum(1 for i in r[pdb]["ligand_instances"] if (i.get('min_hook_distance') or 99)<10)
    print(pdb, "total ligand copies:", n, "pocket copies:", npk)
json.dump(rows, open("/app/analysis/out/covalency_table.json","w"), indent=1)
