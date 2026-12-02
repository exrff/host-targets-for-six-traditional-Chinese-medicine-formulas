"""Crop the PowerPoint PDF and export the same vector artwork to PNG/SVG."""
from pathlib import Path

import pymupdf
from PIL import Image, ImageChops

ROOT = Path(__file__).resolve().parents[1]
stem = ROOT / "图件" / "figure1_host_framework"
source = ROOT / "核对" / "图1PowerPoint全页.pdf"
with pymupdf.open(source) as doc:
    page = doc[0]
    # Keep the graphic and exclude the standalone slide number in the bottom margin.
    area = pymupdf.Rect(0, 0, page.rect.width, page.rect.height * .84)
    footer = pymupdf.Rect(0, area.y1, page.rect.width, page.rect.height)
    page.add_redact_annot(footer, fill=False)
    page.apply_redactions(images=0, graphics=0, text=0)
    sample = page.get_pixmap(clip=area, alpha=False)
    image = Image.frombytes("RGB", (sample.width, sample.height), sample.samples)
    white = Image.new("RGB", image.size, image.getpixel((0, 0)))
    edges = ImageChops.difference(image, white).convert("L").point(lambda v: 255 if v >= 16 else 0)
    box = edges.getbbox()
    if box is None:
        raise ValueError("PowerPoint export does not contain a visible diagram")
    x0,y0,x1,y1=box
    clip = pymupdf.Rect(x0-12, y0-12, x1+12, y1+12) & area
    with pymupdf.open() as cropped:
        out = cropped.new_page(width=clip.width, height=clip.height)
        out.show_pdf_page(out.rect, doc, 0, clip=clip)
        cropped.save(stem.with_suffix(".pdf"), deflate=True, garbage=4)
        out.get_pixmap(dpi=360, alpha=False).save(stem.with_suffix(".png"))
        stem.with_suffix(".svg").write_text(out.get_svg_image(text_as_path=True),encoding="utf-8")


