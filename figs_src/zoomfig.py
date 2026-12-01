import sys,pymupdf,os
S=r"C:\Users\aryab\AppData\Local\Temp\claude\851c23cd01f1841f\b0340ce8-13e2-4b65-b1f9-7ec8b097af5e\scratchpad"
n=sys.argv[1]; x0,y0,x1,y1=[float(v) for v in sys.argv[2:6]]
d=pymupdf.open(os.path.join("..","figs",n+".svg")); p=pymupdf.open("pdf",d.convert_to_pdf())
pg=p[0]; r=pg.rect
clip=pymupdf.Rect(r.x0+x0*r.width,r.y0+y0*r.height,r.x0+x1*r.width,r.y0+y1*r.height)
pg.get_pixmap(dpi=230,clip=clip).save(os.path.join(S,"zoom_"+n+".png"))
