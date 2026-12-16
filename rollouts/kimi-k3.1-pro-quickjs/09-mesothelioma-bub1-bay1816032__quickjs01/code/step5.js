const s=raw.d1,u=raw.d2,c=raw.d4;
const lines=c.split('\n');
const grab=(re,n=40)=>lines.filter(x=>re.test(x)).slice(0,n);
const seq=u.split('\n').slice(1).join('').replace(/\s/g,'');
JSON.stringify({sdf_head:s.split('\n').slice(0,12),sdf_tail:s.split('\n').slice(-35),seq_len:seq.length,seq_tail:seq.slice(-360),cif_title:grab(/^_(?:struct|exptl|entity|refine|cell|symmetry)\./,45),entity:grab(/^(?:[A-Z0-9]+\s+){0,3}(?:polymer|non-polymer|water)/,20),chem:grab(/^_chem_comp\./,30),ligand_context:lines.filter(x=>/BAY|1816032|inhib|BUB1|O43683/.test(x)).slice(0,50)},null,2)