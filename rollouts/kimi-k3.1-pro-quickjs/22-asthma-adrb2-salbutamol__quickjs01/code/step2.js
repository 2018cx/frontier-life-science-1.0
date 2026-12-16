const s=raw.d1;
function grab(re){const m=s.match(re);return m?m[0]:null;}
const lines=s.split('\n');
const interesting=lines.filter(x=>/(_struct\.|_entity\.|_entity_poly\.|_pdbx_entity_nonpoly\.|_chem_comp\.|_struct_asym\.|_exptl\.|_refine\.|_citation\.)/.test(x));
const ligandLines=lines.filter(x=>/SAL|ALB|ADRE|adren|salbut|Salbut/.test(x));
JSON.stringify({header:lines.slice(0,120).join('\n'),interesting:interesting.slice(0,240).join('\n'),matches:ligandLines.slice(0,200).join('\n')},null,2);