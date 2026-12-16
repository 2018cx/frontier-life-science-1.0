const s=raw.d5.split(/\r?\n/);
let out=[];
for(let i=0;i<s.length;i++){
 if(/^_struct\.title|^_entity\.pdbx_description|^_entity_poly\.type|^_entity_poly\.pdbx_strand_id|^_exptl\.method |^_refine\.ls_d_res_high|^_entity\.type|^_pdbx_nonpoly_scheme\.asym_id|^_struct_asym\./.test(s[i])){
  out.push((i+1)+": "+s.slice(i,Math.min(i+5,s.length)).join("\n"));
 }
}
out.push("ChemComp IDs in coordinates:\n"+[...new Set(s.filter(x=>/^HETATM|^ATOM/.test(x)).map(x=>x.split(/\s+/)[5]))].join(", "));
out.push("Header FASTA: "+raw.d2.split("\n")[0]);
out.push("MYH7 FASTA AA count: "+raw.d2.split("\n").slice(1).join("").length);
out.push("Mavacamten SDF title/CID:\n"+raw.d1.split("\n").slice(0,8).join("\n"));
out.join("\n\n")