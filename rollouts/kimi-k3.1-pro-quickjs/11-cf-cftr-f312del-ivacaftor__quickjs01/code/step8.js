const cif=raw.d3.split(/\r?\n/), pdb=raw.d5.split(/\r?\n/);
const pickCif=prefixes=>{
 const out=[];
 for(let i=0;i<cif.length;i++){
   if(prefixes.some(p=>cif[i].startsWith(p))){
     out.push(cif[i]);
     if(prefixes.some(p=>cif[i].trim()===p)){for(let j=i+1;j<Math.min(cif.length,i+7)&&!cif[j].startsWith("#");j++)out.push(cif[j]);}
   }
 }
 return out;
};
const meta=pickCif(["_exptl.","_struct.title","_entity.id","_entity.pdbx_description","_entity.type","_entity.pdbx_mutation","_entity_src_gen.pdbx_gene_src_variant","_pdbx_entity_nonpoly.","_chem_comp.id","_chem_comp.name","_em_3d_reconstruction.resolution","_em_3d_reconstruction.resolution_method","_refine.ls_d_res_high"]);
const pdbmeta=pdb.filter(x=>/^(COMPND|HET |HETNAM|FORMUL|SEQADV|REMARK   2 RESOLUTION)/.test(x));
const seq=raw.d2.split(/\r?\n/).filter(x=>!x.startsWith(">")).join("").trim();
const three={A:"ALA",R:"ARG",N:"ASN",D:"ASP",C:"CYS",Q:"GLN",E:"GLU",G:"GLY",H:"HIS",I:"ILE",L:"LEU",K:"LYS",M:"MET",F:"PHE",P:"PRO",S:"SER",T:"THR",W:"TRP",Y:"TYR",V:"VAL"};
function around(i,n=5){const a=[];for(let j=i-n;j<=i+n;j++)a.push({p:j,wt:seq[j-1],res:three[seq[j-1]]});return a;}
const drugcomp=cif.filter(x=>/_chem_comp\.(id|name)/.test(x));
({cif_construct_metadata:meta,pdb_construct_metadata:pdbmeta,sequence_context_312:around(312),sequence_context_508:around(508)});