const c=raw.d3;
const lines=c.split('\n');
const wanted=lines.filter(x=>/(_struct\.|_entity\.|_entity_poly\.|_citation\.|_exptl\.|_pdbx_entity_nonpoly|_chem_comp\.|_struct_ref|_refine\.)/.test(x)).slice(0,260);
const lig=[...c.matchAll(/^(?:HETATM|ATOM)\s+\d+\s+\S+\s+\S+\s+(\S+)\s+(\S+)\s+(\S+)/gm)].map(m=>m.slice(1,4));
const ligCounts={}; for(const m of c.matchAll(/^HETATM\s+\d+\s+\S+\s+\S+\s+(\S+)\s+(\S+)/gm)){const k=m[1]+' chain '+m[2];ligCounts[k]=(ligCounts[k]||0)+1;}
({title:(c.match(/_struct.title\s+'([^']+)/)||[])[1],wanted:wanted.join('\n').slice(0,24000),ligCounts,sdfHeader:raw.d2.split('\n').slice(0,12).join('\n')})