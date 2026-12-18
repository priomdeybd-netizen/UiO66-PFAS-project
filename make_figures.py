import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from scipy.stats import spearmanr
plt.rcParams.update({"font.size":14,"axes.titlesize":15,"axes.labelsize":14,"xtick.labelsize":13,"ytick.labelsize":13,"legend.fontsize":12,"font.family":"DejaVu Sans"})
d=pd.read_csv("pkg/UiO66_PFAS_paper_package/data/all_samples_merged.csv")
O="figs/"
name={"BA":"Butanoate","PFBA":"PFBA$^-$","OA":"Octanoate","PFOA":"PFOA$^-$"}
col={"BA":"#4C78A8","OA":"#9ECAE9","PFBA":"#E45756","PFOA":"#F58518"}
# Fig1 workflow
fig,ax=plt.subplots(figsize=(11,6.6)); ax.axis("off"); ax.set_xlim(0,10); ax.set_ylim(0,6.4)
def box(x,y,w,h,t,c="#E8EEF7"):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.04,rounding_size=0.1",fc=c,ec="#333",lw=1.4))
    ax.text(x+w/2,y+h/2,t,ha="center",va="center",fontsize=12.5)
def arr(x1,y1,x2,y2): ax.annotate("",xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle="-|>",lw=1.6,color="#333"))
box(0.1,5.0,3.0,1.1,"Zr$_6$ node + missing linker\n(GFN2-xTB optimised)")
box(3.5,5.0,3.0,1.1,"4 ligands: PFOA$^-$, PFBA$^-$,\noctanoate, butanoate")
box(6.9,5.0,3.0,1.1,"30 RDKit conformers\nper ligand (ETKDG/MMFF)")
box(6.9,3.3,3.0,1.1,"Random placement at open\nZr (mono/bi), clash check",c="#FFF3D6")
box(3.5,3.3,3.0,1.1,"160 complexes relaxed\n(GFN2-xTB, gas phase)",c="#FFF3D6")
box(0.1,3.3,3.0,1.1,"Structure filter; tail–Zr\ncontact flag (3.0 Å)",c="#FFF3D6")
box(0.1,1.6,3.0,1.1,"Gas and ALPB-water single\npoints; exchange energy ΔE",c="#E3F3E3")
box(3.5,1.6,3.0,1.1,"Bootstrap CI, permutation\ntest, cut-off scan",c="#E3F3E3")
box(6.9,1.6,3.0,1.1,"GFN1 / IPEA1 cross-check;\nWiberg bond orders",c="#E3F3E3")
box(2.0,0.1,6.0,1.0,"PBE-D3(BJ)/def2-SVP single points on 5 structures\n(PySCF, gas phase): check of xTB",c="#F6DDDD")
arr(3.1,5.55,3.5,5.55);arr(6.5,5.55,6.9,5.55)
arr(8.4,5.0,8.4,4.4);arr(6.9,3.85,6.5,3.85);arr(3.5,3.85,3.1,3.85)
arr(1.6,3.3,1.6,2.7);arr(3.1,2.15,3.5,2.15);arr(6.5,2.15,6.9,2.15)
arr(5.0,1.6,5.0,1.1)
plt.savefig(O+"fig1_workflow.png",dpi=200,bbox_inches="tight"); plt.close()
# Fig2 strip
fig,ax=plt.subplots(figsize=(8.5,5.6)); rng=np.random.default_rng(1)
for i,l in enumerate(["BA","PFBA","OA","PFOA"]):
    s=d[d.ligand==l]
    for k,(m,mk) in enumerate([(False,"o"),(True,"X")]):
        v=s[s.tail_Zr_contact==m].dE_aq.values
        ax.scatter(i+(k-0.5)*0.3+rng.uniform(-0.09,0.09,len(v)),v,s=48,marker=mk,c=col[l],edgecolor="k",lw=0.6,alpha=.85)
        if len(v): ax.hlines(np.median(v),i+(k-0.5)*0.3-0.14,i+(k-0.5)*0.3+0.14,color="k",lw=2.4)
ax.set_xticks(range(4)); ax.set_xticklabels([name[l] for l in ["BA","PFBA","OA","PFOA"]])
ax.set_ylabel("Exchange energy ΔE (kcal/mol)"); ax.axhline(0,c="grey",lw=.8)
ax.scatter([],[],marker="o",c="w",edgecolor="k",label="clean"); ax.scatter([],[],marker="X",c="w",edgecolor="k",label="tail–Zr contact"); ax.plot([],[],c="k",lw=2.4,label="median")
ax.legend(loc="upper center",bbox_to_anchor=(0.5,-0.08),ncol=3,frameon=False); ax.set_title("GFN2-xTB / ALPB water, 160 complexes")
plt.savefig(O+"fig2_exchange_energy.png",dpi=200,bbox_inches="tight"); plt.close()
# Fig3 tail-Zr vs dE
fig,ax=plt.subplots(figsize=(8.5,5.6))
for l in ["BA","OA","PFBA","PFOA"]:
    s=d[d.ligand==l]; ax.scatter(s.tail_Zr_min,s.dE_aq,s=48,c=col[l],edgecolor="k",lw=.6,label=name[l],alpha=.85)
ax.axvline(3.0,ls="--",c="k"); ax.text(2.97,ax.get_ylim()[1]-3,"3.0 Å cut-off",fontsize=12,va="top",ha="right")
ax.set_xlabel("Shortest tail-atom–Zr distance (Å)"); ax.set_ylabel("Exchange energy ΔE (kcal/mol)")
ax.legend(frameon=False,loc="lower right"); ax.set_title("Tail–Zr distance and exchange energy")
plt.savefig(O+"fig3_tailZr_vs_energy.png",dpi=200,bbox_inches="tight"); plt.close()
# Fig4 xTB vs DFT (9 structures)
import pandas as pd
T=pd.read_csv("er/dft_9_structures.csv")
T["o"]=T["mode"].map({"mono":0,"bi":1}); T["f"]=(T.ligand=="PFBA").astype(int); T=T.sort_values(["o","f","structure"]).reset_index(drop=True)
lab=[f"{r.ligand}\n{'mono' if r['mode']=='mono' else 'bi'} {r.structure.split('_')[-1]}"+("*" if r.contact else "") for _,r in T.iterrows()]
x=T.xTB_gas.values; y=T.DFT_gas.values
fig,ax=plt.subplots(figsize=(11,6)); i=np.arange(len(T))
ax.bar(i-.2,x,.4,label="GFN2-xTB",color="#4C78A8"); ax.bar(i+.2,y,.4,label="PBE-D3(BJ)/def2-SVP",color="#E45756")
ax.axhline(0,c="k",lw=.8); ax.set_xticks(i); ax.set_xticklabels(lab,fontsize=12); ax.set_ylabel("Gas-phase ΔE (kcal/mol)")
ax.legend(frameon=False,loc="upper left"); ax.set_title("xTB and DFT on the same GFN2 geometries (9 structures)")
plt.savefig(O+"fig4_xtb_vs_dft.png",dpi=200,bbox_inches="tight"); plt.close()
