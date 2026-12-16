const p=raw.d1;
const het=p.split(/\n/).filter(l=>/^(HET|HETNAM|FORMUL|SITE)/.test(l));
const lig=[...new Set(p.split(/\n/).filter(l=>l.startsWith("HETATM")).map(l=>l.slice(17,20).trim()))];
JSON.stringify({ligands:lig,records:het.slice(0,80).join("\n")});