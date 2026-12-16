function cifSummary(c){
 const L=c.split(/\r?\n/);
 const out={id:(L.find(l=>l.startsWith('_entry.id'))||'').trim(),title:(L.find(l=>l.startsWith('_struct.title'))||'').trim(),method:(L.find(l=>l.startsWith('_exptl.method'))||'').trim(),resolution:(L.find(l=>l.startsWith('_refine.ls_d_res_high'))||'').trim()};
 out.entities=L.filter(l=>/^(\d+ )?(polymer|non-polymer)/.test(l)).slice(0,12);
 out.atomHeader=L.filter(l=>l.trim().startsWith('_atom_site.')).map(l=>l.trim());
 out.atomExample=L.filter(l=>/^(ATOM|HETATM) /.test(l)).slice(0,2);
 out.hetCounts={};L.filter(l=>/^HETATM/.test(l)).forEach(l=>{const a=l.trim().split(/\s+/);const k=a[5]+':'+a[7]+':'+a[8];out.hetCounts[k]=(out.hetCounts[k]||0)+1;});
 return out;
}
({entry7N0D:cifSummary(raw.d9).id, title7N0D:cifSummary(raw.d9).title, entities7N0D:cifSummary(raw.d9).entities, het7N0D:cifSummary(raw.d9).hetCounts, atomHeader4RV6:cifSummary(raw.d6).atomHeader, atomExample4RV6:cifSummary(raw.d6).atomExample, sequenceLength:(raw.d5.split(/\r?\n/).slice(1).join('')).length, drugRecords:raw.d1.split('$$$$').map(rec=>{let cid=(rec.match(/> <PUBCHEM_COMPOUND_CID>\r?\n(\d+)/)||[])[1];let ik=(rec.match(/> <PUBCHEM_IUPAC_INCHIKEY>\r?\n([A-Z-]+)/)||[])[1];let name=(rec.match(/> <PUBCHEM_IUPAC_NAME>\r?\n([^\r\n]+)/)||[])[1];return {cid,ik,name};})});