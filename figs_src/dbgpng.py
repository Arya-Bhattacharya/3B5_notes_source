import sys, importlib, os
import diag
S=r"C:\Users\aryab\AppData\Local\Temp\claude\851c23cd01f1841f\b0340ce8-13e2-4b65-b1f9-7ec8b097af5e\scratchpad"
orig=diag.save
def save(fig,name):
    fig.savefig(os.path.join(S,"dbg_"+name+".png"),dpi=110,bbox_inches="tight",pad_inches=0.04)
    orig(fig,name)
diag.save=save
mod=importlib.import_module(sys.argv[1])
mod.save=save
getattr(mod,sys.argv[2])()
