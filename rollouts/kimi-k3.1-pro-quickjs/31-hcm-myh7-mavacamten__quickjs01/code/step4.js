const cif = raw.d3;
const lines = cif.split(/\r?\n/);
const wanted = [/^data_/, /^_struct\.title/, /^_entity\.pdbx_description/, /^_entity\.type/, /^_entity_poly\.pdbx_seq_one_letter_code/, /^_entity_poly\.entity_id/, /^_entity_poly\.type/, /^_entity_poly\.pdbx_strand_id/, /^_struct_asym\./, /^_entity_src_gen\./, /^_exptl\.method/, /^_refine\.ls_d_res_high/, /^_pdbx_database_status\.recvd_initial_deposition_date/];
let out = [];
for(let i=0;i<lines.length;i++){
  if(wanted.some(r=>r.test(lines[i]))) out.push((i+1)+": "+lines.slice(i,Math.min(i+14,lines.length)).join("\n"));
}
const sdf = raw.d1.split(/\r?\n/);
out.push("SDF first 12 lines:\n"+sdf.slice(0,12).join("\n"));
out.push("FASTA header: "+raw.d2.split("\n")[0]+"\nFASTA length: "+raw.d2.split("\n").slice(1).join("").length);
out.join("\n\n")