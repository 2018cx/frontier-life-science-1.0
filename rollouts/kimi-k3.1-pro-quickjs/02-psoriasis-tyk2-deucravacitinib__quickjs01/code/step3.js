const pdb = raw.d1, sdf = raw.d2;
const lines = pdb.split(/\n/);
const out = {};
out.header = lines.filter(x=>/^(HEADER|TITLE|EXPDTA|REMARK   2 RESOLUTION|COMPND|HETNAM|FORMUL)/.test(x)).slice(0,120);
out.hetGroups = [...new Set(lines.filter(x=>x.startsWith('HETATM')).map(x=>x.slice(17,20).trim()))];
out.ligandCounts = {};
for (const l of lines.filter(x=>x.startsWith('HETATM'))) {
 const r=l.slice(17,20).trim(), c=l.slice(21), key=r+'_'+c;
 out.ligandCounts[key]=(out.ligandCounts[key]||0)+1;
}
out.models = lines.filter(x=>x.startsWith('MODEL')).length;
out.sdfHeader = sdf.split(/\n/).slice(0,15);
out.sdfProperties = sdf.split(/\n/).filter(x=>x.startsWith('>'));
out.sequenceChains = lines.filter(x=>x.startsWith('SEQRES')).slice(0,15);
out.remark350 = lines.filter(x=>x.startsWith('REMARK 350')).slice(0,30);
out;