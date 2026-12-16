"""Rebuild the figure crops used to choose pixel anchors; run from /app."""
from pathlib import Path
import pymupdf as m
p = Path('analysis')
for name, page, crop, zoom, out in [
    ('three', 1, (65,70,239,300), 2, 'three-1-ocr'),
    ('three', 3, (33,60,470,290), 2, 'three-3-ocr'),
    ('three', 4, (65,82,445,590), 2, 'three-4-ocr'),
    ('rabbit-92-105', 3, (88,289,400,480), 1, 'rabbit-92-105-3-plot'),
    ('rabbit-92-105', 4, (90,65,405,355), 2, 'rabbit-92-105-4-ocr'),
    ('okabe', 3, (55,355,446,597), 1, 'okabe-3-plot'),
    ('penta', 2, (68,350,468,585), 2, 'penta-2-ocr'),
    ('penta', 3, (35,55,490,685), 2, 'penta-3-ocr'),
    ('human-60-205', 3, (90,495,455,655), 2, 'human-60-205-3-ocr'),
]:
    print(name, page, crop, zoom, out)
    with m.open(p/'raw'/f'{name}.pdf') as doc:
        doc[page].get_pixmap(matrix=m.Matrix(zoom,zoom), clip=m.Rect(*crop)).save(p/'figures'/f'{out}.png')
