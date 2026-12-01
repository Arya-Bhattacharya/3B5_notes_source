import sys,pymupdf,os
S=r"C:\Users\aryab\AppData\Local\Temp\claude\851c23cd01f1841f\b0340ce8-13e2-4b65-b1f9-7ec8b097af5e\scratchpad"
for n in sys.argv[1:]:
    d=pymupdf.open(os.path.join("..","figs",n+".svg"))
    p=pymupdf.open("pdf",d.convert_to_pdf())
    p[0].get_pixmap(dpi=110).save(os.path.join(S,"fig_"+n+".png"))
