const lines=raw.d5.split(/\r?\n/);
const atoms=lines.filter(x=>/^(ATOM  |HETATM)/.test(x)).map(x=>({record:x.slice(0,6).trim(),name:x.slice(12,16).trim(),comp:x.slice(17,20).trim(),chain:x[21],seq:+x.slice(22,26),icode:x[26],x:+x.slice(30,38),y:+x.slice(38,46),z:+x.slice(46,54),element:x.slice(76,78).trim()}));
const protein=atoms.filter(a=>a.record==="ATOM"&&a.element!=="H");
const ligands={};
for(const a of atoms.filter(a=>a.record==="HETATM"&&a.comp!=="HOH"&&a.element!=="H")){const k=[a.comp,a.chain,a.seq,a.icode].join(":");(ligands[k]??=[]).push(a);}
const d=(a,b)=>Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);
const ligandNear=(site,cutoff)=>Object.fromEntries(Object.entries(ligands).map(([k,ls])=>{let n=0,min=Infinity;for(const a of ls){for(const b of site){const dd=d(a,b);min=Math.min(min,dd);if(dd<=cutoff)n++;}}return [k,{atom_pairs_within_cutoff:n,min_A:+min.toFixed(2)}];}));
const contacts={};
for(const [k,ls] of Object.entries(ligands)){const c={};for(const a of ls)for(const b of protein){const dd=d(a,b);if(dd<=5){const key=[b.comp,b.chain,b.seq].join(":");c[key]=Math.min(c[key]??Infinity,dd);}}contacts[k]=Object.entries(c).map(([residue,min_A])=>({residue,min_A:+min_A.toFixed(2)})).sort((a,b)=>a.min_A-b.min_A).slice(0,20);}
const headers=lines.filter(x=>/^(TITLE|COMPND|SOURCE|HET |HETNAM|FORMUL|SEQADV|DBREF|REMARK   2 RESOLUTION)/.test(x));
const cif=raw.d3.split(/\r?\n/);
const meta=cif.filter(x=>/^_(exptl|struct|em_3d_reconstruction|em_3d_fitting|refine\.ls_d_res_high|pdbx_entity_nonpoly|chem_comp)\./.test(x));
const f312=protein.filter(a=>a.chain==="A"&&a.seq===312);
({ligand_instances:Object.fromEntries(Object.entries(ligands).map(([k,v])=>[k,v.length])),contacts,ligand_to_F312:ligandNear(f312,5),f312:f312.map(a=>[a.comp,a.chain,a.seq,a.name,a.x,a.y,a.z]),PDB_metadata:headers,CIF_selected_metadata:meta});