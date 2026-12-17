"""Extract controlled activity endpoints from the original assay disclosures.
These source tables contain fitted endpoints, not individual well readings.
"""
import json,re,html
from pathlib import Path
from rdkit import Chem
D=Path('/app/analysis/data')
def clean(s):return ' '.join(html.unescape(re.sub('<[^>]*>','',s)).split())
def paragraph(s,ident):return clean(re.search(f'id="{ident}"[^>]*>(.*?)</div>',s,re.S)[1])
def cellrows(s,ident):
 t=re.search(f'<tables id="{ident}".*?</tables>',s,re.S)[0]
 return [[clean(td) for td in re.findall(r'<td\b[^>]*>(.*?)</td>',tr,re.S)] for tr in re.findall(r'<tr\b[^>]*>(.*?)</tr>',t,re.S)]
a=(D/'US11591326B2').read_text(); b=(D/'patent').read_text()
# C3's published drawing (solid OH wedge, amide arm left, tertiary isoquinoline arm right)
# was transcribed as the (S)-alcohol below. This checks full molecular identity, including stereo.
c3=Chem.MolFromSmiles('CC(=O)N1CCC(Nc2cc(C(=O)NC[C@H](O)CN3CCc4ccccc4C3)ncn2)CC1')
c3id=Chem.MolToInchiKey(c3);pubid=Chem.MolToInchiKey(Chem.SDMolSupplier(str(D/'pubchem_sdf'))[0]);assert c3id==pubid
p1=paragraph(a,'p-0314'); p2=paragraph(b,'p-0273');
assert 'C3 stands for Ref 2 (EPZ-015938a)' in p1 and 'control and blank wells' in p2
rows_a=cellrows(a,'TABLE-US-00003');rows_b=cellrows(b,'TABLE-US-00005')
assert any('IC50 (nM)' in row for row in rows_a) and any('(IC50, nM)' in row for row in rows_b)
assays=[dict(source='US11591326B2 Example 59 Table 2', samples=[r for r in rows_a if r[1:2] in [['C1'],['C2'],['C3']]],
 identification='C3 is EPZ-015938a; structure corresponds to InChIKey '+c3id, ic50_nM=float(next(row[2] for row in rows_a if row[1:2]==['C3'])),
 enzyme=paragraph(a,'p-0313'), method=p1),
 dict(source='US12522584B2 enzymatic experiment Table 1',samples=[r for r in rows_b if r[1:2]==['GSK3326595']],
 identification='GSK3326595; PubChem CID 90241742',ic50_nM=float(next(row[2] for row in rows_b if row[1:2]==['GSK3326595'])),method=p2)]
(D.parent/'assay_endpoints.json').write_text(json.dumps(assays,indent=2)+'\n')
print(json.dumps(assays,indent=2))
