"""Render each page of a PDF to PNG for checking: py -3.13 tools/pdf2png.py build/06.pdf build/png [dpi]"""
import sys, os, pymupdf
pdf, out = sys.argv[1], sys.argv[2]
dpi = int(sys.argv[3]) if len(sys.argv) > 3 else 100
os.makedirs(out, exist_ok=True)
stem = os.path.splitext(os.path.basename(pdf))[0]
d = pymupdf.open(pdf)
for i, p in enumerate(d):
    p.get_pixmap(dpi=dpi).save(os.path.join(out, f"{stem}_p{i+1}.png"))
print(f"{stem}: {d.page_count} pages -> {out}")
