const s=raw.d2;
const lines=s.split('\n');
function idsIn(txt,re){return [...new Set([...txt.matchAll(re)].map(m=>m[1]))];}
const het=lines.filter(x=>/^(HET |HETNAM|FORMUL|SITE)/.test(x)).join('\n');
const seq=lines.filter(x=>/^SEQRES/.test(x)).join('\n');
const title=lines.filter(x=>/^(TITLE|COMPND|SOURCE)/.test(x)).join('\n');
({het:het.slice(0,12000),seq:seq.slice(0,18000),title:title});