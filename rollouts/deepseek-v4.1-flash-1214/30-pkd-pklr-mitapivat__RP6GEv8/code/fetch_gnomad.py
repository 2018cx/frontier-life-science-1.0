#!/usr/bin/env python3
import json,subprocess,sys
from resolve_public import resolve
ip=resolve('gnomad.broadinstitute.org')[0]
q='''query { gene(gene_symbol: "PKLR", reference_genome: GRCh38) {
 gene_id symbol chrom start stop
 variants { pLI oe_lof oe_lof_lower oe_lof_upper oe_mis oe_mis_lower oe_mis_upper }
 } }'''
r=subprocess.run(['curl','-sS','--fail','--resolve',f'gnomad.broadinstitute.org:443:{ip}','-H','Content-Type: application/json','--data-binary',json.dumps({'query':q}),'https://gnomad.broadinstitute.org/api'],capture_output=True,text=True)
if r.returncode: raise RuntimeError(r.stderr)
open('/app/data/raw/gnomad/gene_constraint.json','w').write(r.stdout+'\n')
print(r.stdout)
