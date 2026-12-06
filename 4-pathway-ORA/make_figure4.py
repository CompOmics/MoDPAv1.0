"""Combine the two panels of Figure 4 into one SVG and one PNG.

Panel a is the PTM composition of the clusters (ptms-per-cluster.svg/.png) and panel b the
heatmap of the top three Reactome pathways per enriched cluster (reactome-clustermap-all.svg/.png),
both written by run_reactome_enrichment.py into the ORA result folder. The panels are stacked at
their original size, so the font sizes of the two panels match, and labelled "a" and "b".

    python make_figure4.py <ORA result folder> [output prefix]

Writes <output prefix>.svg and <output prefix>.png (default prefix: <ORA result folder>/figure4).
The SVG embeds both panels as vector graphics; the PNG is assembled from the two 300 dpi PNGs.
Only the standard library, Pillow and matplotlib (for the font file) are needed.
"""
import pathlib
import re
import sys

import matplotlib
from PIL import Image, ImageDraw, ImageFont

PANELS = [("a", "ptms-per-cluster"), ("b", "reactome-clustermap-all")]
DPI = 300                 # resolution of the panel PNGs written by the notebook
LABEL_WIDTH = 30          # pt, left margin that holds the panel letters
TOP = 10                  # pt, space above panel a
GAP = 25                  # pt, space between the panels
LABEL_SIZE = 20           # pt, panel letters


def svg_body(path: pathlib.Path, prefix: str):
    """Return (width, height, inner svg element) of a matplotlib SVG, with every id prefixed."""
    text = path.read_text(encoding="utf-8")
    text = re.sub(r"<\?xml.*?\?>|<!DOCTYPE.*?>|<metadata>.*?</metadata>", "", text, flags=re.S)
    m = re.search(r'<svg[^>]*width="([\d.]+)pt" height="([\d.]+)pt" viewBox="([^"]+)"', text)
    width, height, viewbox = float(m.group(1)), float(m.group(2)), m.group(3)
    # ids must be unique in the combined file: both panels define the same glyphs and clip paths
    text = re.sub(r'id="([^"]+)"', rf'id="{prefix}\1"', text)
    text = re.sub(r'url\(#([^)]+)\)', rf'url(#{prefix}\1)', text)
    text = re.sub(r'xlink:href="#([^"]+)"', rf'xlink:href="#{prefix}\1"', text)
    inner = re.sub(r"^\s*<svg[^>]*>|</svg>\s*$", "", text.strip(), flags=re.S)
    return width, height, viewbox, inner


def main(folder, out_prefix=None):
    folder = pathlib.Path(folder)
    out_prefix = pathlib.Path(out_prefix) if out_prefix else folder / "figure4"

    # ---- SVG
    parts, y, width = [], TOP, 0.0
    for label, stem in PANELS:
        w, h, viewbox, inner = svg_body(folder / f"{stem}.svg", f"{label}_")
        parts.append(f'<text x="2" y="{y + LABEL_SIZE * 0.8:.2f}" font-family="DejaVu Sans, Arial, sans-serif" '
                     f'font-weight="bold" font-size="{LABEL_SIZE}pt">{label}</text>')
        # unitless sizes: the user units of the combined file are points (see the outer viewBox)
        parts.append(f'<svg x="{LABEL_WIDTH}" y="{y:.2f}" width="{w}" height="{h}" viewBox="{viewbox}">'
                     f'{inner}</svg>')
        width = max(width, LABEL_WIDTH + w)
        y += h + GAP
    height = y - GAP
    svg = ('<?xml version="1.0" encoding="utf-8" standalone="no"?>\n'
           f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" version="1.1" '
           f'width="{width:.2f}pt" height="{height:.2f}pt" viewBox="0 0 {width:.2f} {height:.2f}">\n'
           f'<rect width="100%" height="100%" fill="white"/>\n' + "\n".join(parts) + "\n</svg>\n")
    out_prefix.with_suffix(".svg").write_text(svg, encoding="utf-8")

    # ---- PNG, same layout at DPI
    px = DPI / 72
    images = [Image.open(folder / f"{stem}.png").convert("RGB") for _, stem in PANELS]
    W = round(LABEL_WIDTH * px) + max(im.width for im in images)
    H = round(TOP * px) + sum(im.height for im in images) + round(GAP * px) * (len(images) - 1)
    canvas = Image.new("RGB", (W, H), "white")
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.truetype(str(pathlib.Path(matplotlib.get_data_path()) / "fonts/ttf/DejaVuSans-Bold.ttf"),
                              round(LABEL_SIZE * px))
    y = round(TOP * px)
    for (label, _), im in zip(PANELS, images):
        canvas.paste(im, (round(LABEL_WIDTH * px), y))
        draw.text((round(2 * px), y), label, fill="black", font=font)
        y += im.height + round(GAP * px)
    canvas.save(out_prefix.with_suffix(".png"), dpi=(DPI, DPI))
    print(f"wrote {out_prefix.with_suffix('.svg')} and {out_prefix.with_suffix('.png')} "
          f"({width:.0f} x {height:.0f} pt; {W} x {H} px)")


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    main(*sys.argv[1:])
