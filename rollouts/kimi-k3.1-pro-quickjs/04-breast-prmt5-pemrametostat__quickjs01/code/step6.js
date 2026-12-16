function inspect(txt){
 const L=txt.split('\n');
 const contexts=(re,n=12)=>{let a=[];for(let i=0;i<L.length;i++)if(re.test(L[i]))a.push(L.slice(Math.max(0,i-2),Math.min(L.length,i+n)).join('\n'));return a.slice(0,15)};
 return {id:L[0],bytes:txt.length,
 title:contexts(/^_struct.title/,5),
 citation:contexts(/^_citation.title/,6),
 exptl:L.filter(x=>/^_exptl.method|^_refine.ls_d_res_high/.test(x)),
 entities:contexts(/^_entity.id/,20),
 nonpoly:contexts(/^_pdbx_entity_nonpoly.entity_id/,15),
 chem:contexts(/^_chem_comp.id/,25),
 polymer:contexts(/^_entity_poly.pdbx_seq_one_letter_code_can/,8).slice(0,2),
 het_counts:L.filter(x=>x.startsWith('HETATM')).reduce((m,x)=>{const f=x.trim().split(/\s+/);m[f[5]]=(m[f[5]]||0)+1;return m},{})
 };
}
({p4G61:inspect(raw.d3),p6V0P:inspect(raw.d5)});