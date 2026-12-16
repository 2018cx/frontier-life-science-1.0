#!/usr/bin/env python3
"""OCR a scanned USPTO PDF and write page-delimited text plus JSON boxes."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pymupdf
from rapidocr_onnxruntime import RapidOCR


def main(pdf_path: str, out_prefix: str, dpi: int = 240):
    pdf = pymupdf.open(pdf_path)
    engine = RapidOCR()
    scale = dpi / 72
    text_parts = []
    records = []
    for index, page in enumerate(pdf):
        pix = page.get_pixmap(matrix=pymupdf.Matrix(scale, scale), alpha=False)
        image = pix.tobytes("png")
        result, _ = engine(image)
        lines = []
        if result:
            # RapidOCR returns rows sorted approximately top-to-bottom.
            result = sorted(result, key=lambda row: (round(row[0][0][1] / 8), row[0][0][0]))
            for box, text, confidence in result:
                lines.append(text)
                records.append(
                    {
                        "page": index + 1,
                        "text": text,
                        "confidence": float(confidence),
                        "box": box,
                    }
                )
        text_parts.append(f"\n===== PAGE {index + 1} =====\n" + "\n".join(lines))
        print(f"page {index + 1}/{len(pdf)}: {len(lines)} lines", flush=True)
    Path(out_prefix + ".txt").write_text("\n".join(text_parts))
    Path(out_prefix + ".json").write_text(json.dumps(records, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 240)
