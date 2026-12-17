"""Read ibuprofen's plotted points from the ToxCast ovine COX-1 screen."""

from pathlib import Path

import fitz


PDF = Path("/app/analysis/sc_aeid_583.pdf")

# The printed page 243 is page index 242 in this PDF. Its lower-left panel is
# the ibuprofen assay. Axis tick locations are read from the vector PDF.
page = fitz.open(PDF)[242]
panel = fitz.Rect(33.48, 488.04, 271.79, 743.56)
tick_y = [(499.66, 30), (582.91, 25), (666.17, 20)]

points = []
for drawing in page.get_drawings():
    bounds = drawing["rect"]
    if (
        panel.contains(bounds)
        and drawing["fill"] == (0.0, 0.0, 0.0)
        and 3.5 <= bounds.width <= 4.5
        and 3.5 <= bounds.height <= 4.5
    ):
        center_x = (bounds.x0 + bounds.x1) / 2
        center_y = (bounds.y0 + bounds.y1) / 2
        if abs(center_x - 152.63) < 1:
            activity = 20 + (666.17 - center_y) * (10 / (666.17 - 499.66))
            points.append(activity)

print("PDF page: 243")
print("Chemical: DTXSID5020732, Ibuprofen")
print("Assay: AEID 583, NVS_ENZ_oCOX1")
print("Nominal concentration: 25 µM")
print("Plotted Percent Activity readings, axis-interpolated:")
for value in sorted(points):
    print(f"  {value:.1f}%")
print("Displayed cutoff: 30%")
print("Displayed hitcall: 0")
