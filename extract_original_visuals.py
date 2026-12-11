#!/usr/bin/env python3
"""Extract the existing slide images without redrawing or changing their pixels."""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path

from pptx import Presentation
from PIL import Image

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "data" / "presentation_source.pptx"
FIGURES = ROOT / "figures"
SLIDES = (2, 5, 6, 7, 8)
KNOWN_SLIDE7_NOTE = (
    "Original embedded graphic reports RF AUC 0.705 (31 isolates, 9 series); "
    "the bundled reproducible reanalysis reports RF AUC 0.551 (37 isolates, 10 series). "
    "The image is preserved as shown and must not be cited as the reanalysis result."
)


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> None:
    if not SOURCE.is_file():
        raise SystemExit(f"Missing original presentation: {SOURCE}")
    FIGURES.mkdir(exist_ok=True)
    deck = Presentation(str(SOURCE))
    rows = []
    for slide_number in SLIDES:
        slide = deck.slides[slide_number - 1]
        images = [shape.image for shape in slide.shapes if shape.shape_type == 13]
        if len(images) != 1:
            raise SystemExit(
                f"Slide {slide_number}: expected one embedded picture, found {len(images)}"
            )
        image = images[0]
        if image.ext.lower() != "png":
            raise SystemExit(f"Slide {slide_number}: expected PNG, found {image.ext}")
        filename = f"slide_{slide_number}_original.png"
        payload = image.blob
        target = FIGURES / filename
        target.write_bytes(payload)
        with Image.open(target) as check:
            check.verify()
            width, height = image.size
        rows.append({
            "slide": slide_number,
            "file": f"figures/{filename}",
            "source": "data/presentation_source.pptx (embedded picture, byte-identical)",
            "width_px": width,
            "height_px": height,
            "sha256": sha256(payload),
            "status": "Extracted unchanged; values not recalculated by extraction",
            "note": KNOWN_SLIDE7_NOTE if slide_number == 7 else "",
        })
    with (ROOT / "FIGURE_MANIFEST.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["slide", "file", "source", "width_px", "height_px", "sha256", "status", "note"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"Extracted {len(rows)} existing slide images without modification.")


if __name__ == "__main__":
    main()
