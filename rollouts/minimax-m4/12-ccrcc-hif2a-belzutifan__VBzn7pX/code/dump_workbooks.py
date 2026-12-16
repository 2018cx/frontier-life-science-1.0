from openpyxl import load_workbook
from pathlib import Path
import json, sys
out=Path('/app/analysis/dumps'); out.mkdir(exist_ok=True)
for p in sorted(Path('/app/analysis/workbooks').glob('*.xlsx')):
    wb_f=load_workbook(p,data_only=False)
    wb_v=load_workbook(p,data_only=True)
    meta={'properties':{k:getattr(wb_f.properties,k) for k in ('title','subject','creator','description','keywords','category','created','modified','lastModifiedBy')},
          'defined_names':{str(k):v.attr_text for k,v in wb_f.defined_names.items()},
          'sheets':[]}
    lines=[]
    for wsf in wb_f.worksheets:
        wsv=wb_v[wsf.title]
        meta['sheets'].append({'title':wsf.title,'state':wsf.sheet_state,'max_row':wsf.max_row,'max_column':wsf.max_column,
                               'merged':[str(x) for x in wsf.merged_cells.ranges],
                               'hidden_rows':[i for i,d in wsf.row_dimensions.items() if d.hidden],
                               'hidden_cols':[i for i,d in wsf.column_dimensions.items() if d.hidden]})
        lines.append(f'### SHEET {wsf.title!r} state={wsf.sheet_state} rows={wsf.max_row} cols={wsf.max_column}')
        for row in wsf.iter_rows():
            vals=[]
            for c in row:
                if c.value is not None or c.comment is not None:
                    item=f'{c.coordinate}={c.value!r}'
                    if c.comment: item+=f' COMMENT={c.comment.text!r}'
                    if isinstance(c.value,str) and c.value.startswith('='):
                        item+=f' CACHED={wsv[c.coordinate].value!r}'
                    vals.append(item)
            if vals: lines.append(' | '.join(vals))
        lines.append('')
    (out/(p.stem+'.txt')).write_text('\n'.join(lines))
    (out/(p.stem+'_metadata.json')).write_text(json.dumps(meta,default=str,indent=2))
    print(p.name, 'sheets',len(wb_f.worksheets),'wrote',out/(p.stem+'.txt'))
