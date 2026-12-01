"""Contact sheet of a note's figures for checking: py -3.13 tools/figsheet.py 01 <out_dir>"""
import sys, os, glob, io, pymupdf
from PIL import Image, ImageDraw
nn, out = sys.argv[1], sys.argv[2]
root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figs")
ims = []
for f in sorted(glob.glob(os.path.join(root, f"{nn}_*.svg"))):
    d = pymupdf.open(f); pdf = pymupdf.open("pdf", d.convert_to_pdf())
    pix = pdf[0].get_pixmap(dpi=85)
    im = Image.open(io.BytesIO(pix.tobytes("png"))).convert("RGB")
    ImageDraw.Draw(im).text((4, 2), os.path.basename(f), fill=(200, 0, 0))
    ims.append(im)
W = 1100; x = y = rowh = 0; placed = []
for im in ims:
    if im.width > W: im = im.resize((W, int(im.height * W / im.width)))
    if x + im.width > W: x, y, rowh = 0, y + rowh + 8, 0
    placed.append((im, x, y)); x += im.width + 8; rowh = max(rowh, im.height)
sheet = Image.new("RGB", (W, y + rowh + 4), "white")
for im, px, py in placed: sheet.paste(im, (px, py))
os.makedirs(out, exist_ok=True); p = os.path.join(out, f"sheet_{nn}.png"); sheet.save(p); print(p, sheet.size)
