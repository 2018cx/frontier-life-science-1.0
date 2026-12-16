"""Read the public PMDA plots and compare mid-curve levels on their log-dose axes."""
from pathlib import Path
import math
import numpy as np
import pymupdf
from PIL import Image

A = Path(__file__).resolve().parent
pdf = pymupdf.open(A / 'pmda_H100.pdf')
# Pixel anchors at 3x render scale from the axis ticks, in the clipped image.
# Each pair of brackets encloses the drawn curve near its half-control crossing.
figures = [
    (5, (156, -13, 817, -5), (131.5, 403.5), ('erenumab', 'CGRP8-37'), ((493, 516), (537, 550))),
    (6, (229, -13, 955, -5), (147.5, 470), ('erenumab', 'CGRP8-37'), ((455, 473), (634, 650))),
    (7, (177, -15, 754, -4), (131, 413), ('erenumab', 'CGRP'), ((427, 446), (632, 667))),
]
for page_no, (x0, log0, x1, log1), (y100, y20), names, bounds in figures:
    page = pdf[page_no-1]
    rect = page.get_image_rects(page.get_images()[0][0])[0]
    image = A / f'assay_chart{page_no-4}.png'
    page.get_pixmap(matrix=pymupdf.Matrix(3,3), clip=rect).save(image)
    pixels = np.asarray(Image.open(image).convert('L'))
    y50 = round(y100 + (y20-y100) * 50 / 80)
    crossings = []
    for name, (left,right) in zip(names,bounds):
        # Vary the cutoff and scanline around 50 to expose sensitivity to line thickness.
        samples = []
        for y in range(y50-2,y50+3):
            for threshold in (75,100,150):
                xs = np.flatnonzero(pixels[y,left:right] < threshold) + left
                if len(xs):
                    samples.append(float(np.median(xs)))
        x = float(np.median(samples)); log_molar = log0 + (x-x0)/(x1-x0)*(log1-log0)
        nm = 10**(log_molar+9)
        crossings.append(nm)
        print(f'Figure {page_no-4}, {name}: y={y50}, x={x:.1f}, 50%-control crossing {nm:.4g} nM')
    print('Second/first midpoint ratio',round(crossings[1]/crossings[0],2))

# Report-derived rate-constant check, separate from the digitized competition curves.
kon, koff = 8.3e7, 11e-3
print('From dossier rates: half-time min',round(math.log(2)/koff,1),
      'simple-model kinetic Kd pM',round(koff/kon*1e12,1), 'kinetic/equilibrium estimate ratio',round(koff/kon/56e-12,2))
