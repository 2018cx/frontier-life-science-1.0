function info(cif){
 const lines=cif.split(/\r?\n/);
 let o={};
 o.title=(cif.match(/^_struct\.title\s+(.+)/)||[])[1]||null;
 o.method=(cif.match(/^_exptl\.method\s+(.+)/)||[])[1]||null;
 o.resolution=(cif.match(/^_refine\.ls_d_res_high\s+(.+)/)||[])[1]||null;
 o.entityRows=lines.filter(l=>/^\d+\s+(polymer|non-polymer|water)\s/.test(l));
 o.entityDescriptions=[...cif.matchAll(/^_entity\.pdbx_description\s+(.+)/g)].map(m=>m[1]);
 o.chemComps=[...new Set(lines.filter(l=>/^(ATOM|HETATM)/.test(l)).map(l=>l.split(/\s+/)[5]))];
 o.connections=lines.filter(l=>l.startsWith("_struct_conn.")||/^(disulf|covale|metalc|hydrog|saltbr|mismat)/.test(l)).slice(0,60);
 o.ligandMentions=lines.filter(l=>/\b(MAV|MCK|MYK|MVA|6C8)\b/i.test(l)).slice(0,60);
 o.seqLines=lines.filter(l=>l.startsWith("_entity_poly.pdbx_seq_one_letter_code"));
 return o;
}
const sdfLines=raw.d1.split(/\r?\n/);
let props=[];
for(let i=0;i<sdfLines.length;i++) if(/^>\s*</.test(sdfLines[i])) props.push(sdfLines.slice(i,i+3).join(" | "));
JSON.stringify({structure:info(raw.d9), pubchemSDF:props, myh7Length:raw.d2.split("\n").slice(1).join("").length},null,2)