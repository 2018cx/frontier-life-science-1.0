const L=raw.d2.split('\n');
const kv=(key,n=3)=>{const i=L.findIndex(l=>l.startsWith(key)); return i<0?'':L.slice(i,i+n).join('\n');};
const comp=kv('_chem_comp.id ',12);
const lig=L.filter(l=>l.startsWith('HETATM')&&!l.includes(' HOH '));
const toks=lig.slice(0,3).map(l=>l.trim().split(/\s+/));
const ligids=[...new Set(lig.map(l=>l.trim().split(/\s+/)[3]))];
const atom=L.filter(l=>/^(ATOM  |HETATM)/.test(l)).map(l=>{const t=l.trim().split(/\s+/);return {type:t[0],a:t[3],res:t[5],chain:t[6],n:t[8],x:+t[10],y:+t[11],z:+t[12]};});
const out={}; for(const id of ligids){const la=atom.filter(a=>a.type==='HETATM'&&a.res===id);out[id]={n:la.length,resnums:[...new Set(la.map(a=>a.chain+':'+a.n))],contacts:[...new Set(atom.filter(a=>a.type==='ATOM  '&&la.some(b=>(a.x-b.x)**2+(a.y-b.y)**2+(a.z-b.z)**2<16)).map(a=>`${a.chain}:${a.res}${a.n}:${a.a}`))]};}
({chem_comp_block:comp, ligids, ligand_first_tokens:toks, ligand_analysis:out, exptl:kv('_exptl.method ',1), resolution:L.filter(l=>l.startsWith('_refine.ls_d_res_high')).join('\n'), title:kv('_struct.title ',1)})