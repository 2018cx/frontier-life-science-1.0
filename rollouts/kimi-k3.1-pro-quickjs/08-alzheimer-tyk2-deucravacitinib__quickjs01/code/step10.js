const s=raw.d1,L=s.split(/\r?\n/);
const seqRow=L.findIndex(x=>x.startsWith("_entity_poly.pdbx_seq_one_letter_code_can"));
let crystal=L.slice(seqRow+1,seqRow+12).filter(x=>/^[A-Z;]+$/.test(x.trim())).join("").replace(/;/g,"");
const tags=L.filter(x=>x.startsWith("_pdbx_poly_seq_scheme."));let rows=[];
const st=tags.length?L.findIndex((x,i)=>i>L.findIndex(y=>y.startsWith("_pdbx_poly_seq_scheme."))&&x.trim()==="_pdbx_poly_seq_scheme.auth_seq_num"):-1;
for(let i=st+1;i<L.length;i++){if(L[i].startsWith("#"))break;if(L[i].trim())rows.push(L[i].trim().split(/\s+/))}
const map={};for(const p of rows){if(p.length>=9&&p[2]!=="?"&&p[5]!=="?")map[p[5]]=map[p[5]]||p[3]}
const U=raw.d5.split("\n").slice(1).join("");const pairs=[];for(const [auth,mon] of Object.entries(map))pairs.push([+auth,mon,U[+auth-1]]);
let matches=pairs.filter(x=>x[1]===x[2]).length;const compRows=L.filter(x=>/^LB7 /.test(x));
const out={pdbSchemeRows:rows.length,example:rows.slice(0,3),mapped:pairs.length,authToUniProtExact:matches,authToUniProtFraction:matches/pairs.length,mismatches:pairs.filter(x=>x[1]!==x[2]).slice(0,12),crystalSeqLength:crystal.length,crystalSeq:crystal,ligChemComp:compRows};
let stats=L.filter(x=>/^_reflns\.(d_resolution_high|number_all|percent_possible_obs)|^_refine\.(ls_R_factor_all|ls_R_factor_R_work|ls_R_factor_R_free|ls_d_res_high)/.test(x));out.xray=stats;
out;