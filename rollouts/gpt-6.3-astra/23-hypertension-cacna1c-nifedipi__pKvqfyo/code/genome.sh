set -e
zcat fin.gz | LC_ALL=C awk 'NR>1 && $7+0 <5e-8 && $11>0.01 && $11<0.99 {k=$1":"int($2/1000000); if(!(k in p)||$7+0<p[k]){p[k]=$7+0;row[k]=$0}} END{for(k in p) print row[k]}' > windows.tsv
cut -f1 windows.tsv |sort -n |uniq -c
wc -l windows.tsv
