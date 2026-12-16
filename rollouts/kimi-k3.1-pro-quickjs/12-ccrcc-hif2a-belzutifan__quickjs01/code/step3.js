const s=raw.d2;
const lines=s.split('\n');
const keep=lines.filter(x=>/^(HEADER|TITLE|COMPND|SOURCE|KEYWDS|EXPDTA|REMARK   2|REMARK 350|REMARK 465|HETNAM|FORMUL|SEQRES|DBREF|SITE|REMARK 800)/.test(x));
keep.slice(0,240).join('\n');