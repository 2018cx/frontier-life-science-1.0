const c=raw.d3;
const lines=c.split('\n');
const pick=(re)=>lines.filter(x=>re.test(x)).slice(0,80);
const out={
 bytes:c.length,
 titles:pick(/^_(?:struct\.|citation\.|exptl\.|refine\.ls_d_res_high|cell\.|symmetry\.)/).slice(0,35),
 entities:pick(/^_entity(?:\.|_pdbx_)/).slice(0,40),
 chem_fields:pick(/^_chem_comp\./).slice(0,40),
 ligand_rows:lines.filter(x=>/^(?:SAM|SAH|SFN|SIN|LLY|GSK|A1|EOH|SO4|PO4|MPD|EDO|GOL|ACT|DMS|IMD|FMT|CL|NA|MG|ZN)\s+/i.test(x)).slice(0,100),
 pdbx_nonpoly:pick(/^_pdbx_entity_nonpoly/).concat(lines.filter((x,i)=>i>0&&/^_pdbx_entity_nonpoly/.test(lines[i-1]))).slice(0,50),
 seq_fields:pick(/^_entity_poly(?:\.|_seq\.)/).slice(0,30),
 uniprot_len:raw.d1.split('\n').slice(1).join('').length,
 pubchem_first:raw.d2.split('\n').slice(0,8)
};
out;