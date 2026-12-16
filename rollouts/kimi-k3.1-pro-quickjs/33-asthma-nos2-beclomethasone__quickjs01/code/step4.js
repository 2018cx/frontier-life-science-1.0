const ids = Object.keys(raw);
({ids, lens: ids.map(k=>[k, raw[k].length])})