const fasta=raw.d1; const cif=raw.d2;
function grabs(s,re){return (s.match(re)||[]).slice(0,80).join("\n")}
const out={fasta_bytes:fasta.length,fasta_lines:fasta.split("\n").length,fasta_tail:fasta.slice(-300),cif_bytes:cif.length,title:grabs(cif,/^(_struct.title|_struct_keywords|_entity|_entity_poly|_exptl|_refine|_pdbx_audit|_citation)[^\n]*/gm),entity_block:grabs(cif,/^[^\n]*(lanadelumab|kallikrein|Kallikrein|KLKB1|antibody|Antibody|heavy|Heavy|light|Light)[^\n]*/gm)};
out;