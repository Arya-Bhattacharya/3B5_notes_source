"""Flag glyphs that print on top of other glyphs: py -3.13 tools/overlap_check.py <dir with NN.pdf or a merged pdf>"""
import sys, glob, os, pymupdf
sys.stdout.reconfigure(encoding="utf-8")
def chars(page):
    out = []
    for b in page.get_text("rawdict")["blocks"]:
        for l in b.get("lines", []):
            for s in l["spans"]:
                for c in s["chars"]:
                    if c["c"].strip():
                        r = pymupdf.Rect(c["bbox"]); h = r.height
                        out.append((pymupdf.Rect(r.x0+0.15*r.width, r.y0+0.3*h, r.x1-0.15*r.width, r.y1-0.3*h), c["c"], s["font"]))
    return out
a = sys.argv[1]
files = [a] if a.endswith(".pdf") else sorted(glob.glob(os.path.join(a, "[0-9][0-9].pdf")))
for f in files:
    d = pymupdf.open(f)
    for pno, page in enumerate(d):
        C = chars(page); hits = {}; grid = {}
        for j, (r, c, ff) in enumerate(C):
            for gx in range(int(r.x0)//20, int(r.x1)//20 + 1):
                for gy in range(int(r.y0)//20, int(r.y1)//20 + 1): grid.setdefault((gx, gy), []).append(j)
        for i, (r1, c1, f1) in enumerate(C):
            if "KaTeX" in f1: continue            # body-text glyph vs anything
            cand = set()
            for gx in range(int(r1.x0)//20, int(r1.x1)//20 + 1):
                for gy in range(int(r1.y0)//20, int(r1.y1)//20 + 1): cand.update(grid.get((gx, gy), []))
            for j in cand:
                if i == j: continue
                r2, c2, f2 = C[j]; x = r1 & r2
                if not x.is_empty and x.width > 1 and x.height > 1:
                    y = round(r1.y0 / 6) * 6
                    hits.setdefault(y, []).append(c1 + c2)
        for y, v in sorted(hits.items()):
            line = "".join(ch for ch, _, _ in sorted(((c, r.x0, 0) for r, c, ff in C if abs(r.y0 - y) < 6 and "KaTeX" not in ff), key=lambda t: t[1]))[:70]
            print(f"{os.path.basename(f)} p{pno+1} y={y}: {len(v)} glyph clashes | {line}")
