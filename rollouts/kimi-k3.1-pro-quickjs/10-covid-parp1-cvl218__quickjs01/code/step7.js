const c=raw.d6, lines=c.split(/\r?\n/);
const loops=(prefix)=>{const idx=lines.findIndex(l=>l.startsWith(prefix)); return idx<0?null:lines.slice(Math.max(0,idx-5),idx+90).join('\n');};
const atom=lines.findIndex(l=>l==='_atom_site.group_PDB');
const head=lines.slice(atom,atom+45);
const ligandLines=lines.filter(l=>/^HETATM/.test(l));
const residues={}; ligandLines.forEach(l=>{let a=l.trim().split(/\s+/); residues[a[5]+':'+a[6]+':'+a[8]]=(residues[a[5]+':'+a[6]+':'+a[8]]||0)+1;});
({cifBytes:c.length,head:head.join('\n'),hetResidues:residues,entity:loops('_entity.id'),citation:lines.filter(l=>/^_exptl|^_struct.title|^_citation.title/.test(l)),refine:lines.filter(l=>/^_refine.ls_d_res_high|^_refine.ls_R_factor_R_work/.test(l)).map((x,i,a)=>x+' '+lines[lines.indexOf(x)+1]).slice(0,10)});