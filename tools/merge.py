"""Merge build/NN.pdf (00..13) into the final document: py -3.13 tools/merge.py <build_dir> <out.pdf>"""
import sys, os, glob, pymupdf
build, out = sys.argv[1], sys.argv[2]
doc = pymupdf.open()
toc = []
for f in sorted(glob.glob(os.path.join(build, "[0-9][0-9].pdf"))):
    d = pymupdf.open(f)
    title = d[0].get_text().strip().splitlines()[0][:80] if d.page_count else os.path.basename(f)
    toc.append([1, title, doc.page_count + 1])
    doc.insert_pdf(d)
doc.set_toc(toc)
doc.save(out, garbage=3, deflate=True)
print(f"merged {len(toc)} notes, {doc.page_count} pages -> {out}")
