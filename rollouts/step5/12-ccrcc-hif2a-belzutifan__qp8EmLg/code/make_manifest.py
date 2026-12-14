from pathlib import Path
import hashlib
items=[
('A','https://dm5migu4zj3pb.cloudfront.net/manuscripts/201000/201639/JCI201639.sdval.xlsx','/app/analysis/workbook_A.xlsx'),
('B','https://dm5migu4zj3pb.cloudfront.net/manuscripts/204000/204613/JCI204613.sdval.xlsx','/app/analysis/workbook_B.xlsx'),
]
lines=[]
for label,url,path in items:
    p=Path(path)
    lines.append(f'{label}\t{url}\t{p.stat().st_size} bytes\tsha256 {hashlib.sha256(p.read_bytes()).hexdigest()}')
Path('/app/analysis/input_manifest.txt').write_text('\n'.join(lines)+'\n')
print('\n'.join(lines))
