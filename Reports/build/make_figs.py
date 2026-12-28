import csv, os
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
for w in ("Regular","Bold"): fm.fontManager.addfont(f"/usr/share/fonts/truetype/lato/Lato-{w}.ttf")
plt.rcParams.update({"font.family":"Lato","font.size":15,"axes.spines.top":False,"axes.spines.right":False,
 "axes.edgecolor":"#999","axes.labelcolor":"#333","xtick.color":"#555","ytick.color":"#555","axes.grid":True,
 "grid.color":"#e8e8e8","axes.axisbelow":True,"legend.frameon":False,"savefig.dpi":220})
H=os.path.dirname(os.path.abspath(__file__)); R=H+"/../.."; C=R+"/Verification_v3/analysis/csv/"
B,O,A="#257de0","#f47230","#00b894"
def load(n):
    d=np.genfromtxt(C+n+".csv",delimiter=",",names=True); return d
def save(f,n): f.savefig(f"{H}/fig/{n}.png",bbox_inches="tight",facecolor="white"); plt.close(f)
edges=[0,5,10,15,20,25,30]; mid=np.arange(2.5,30,5)
def prof(names):
    ys,es=[],[]
    for n in names:
        d=load(n); m=d["heating_eV_per_source"].mean(); y=[];e=[]
        for a,b in zip(edges,edges[1:]):
            k=(d["r_mm"]>=a)&(d["r_mm"]<b); y.append(d["heating_eV_per_source"][k].mean()/m)
            e.append(np.sqrt((d["std_dev_eV_per_source"][k]**2).sum())/k.sum()/m)
        ys.append(y);es.append(e)
    return np.mean(ys,0),np.sqrt((np.array(es)**2).sum(0))/len(names)
# schematic
f,ax=plt.subplots(1,2,figsize=(12,4.3))
for a,t in zip(ax,("Uniform flood source","Isotropic point source")):
    a.set_xlim(-6.6,2.2);a.set_ylim(-3.3,3.3);a.set_aspect("equal");a.axis("off");a.set_title(t,weight="bold",fontsize=17)
    a.add_patch(Rectangle((0,-2.16),.6,4.32,fc="#cce3fd",ec=B,lw=1.5))
    for i in range(1,24): a.plot([0,.6],[-2.16+.18*i]*2,color=B,lw=.5)
    a.text(.3,2.4,"LYSO",ha="center",fontsize=14);a.text(.85,0,"24 × 24",va="center",fontsize=14)
    a.annotate("",(0,-2.6),(-5,-2.6),arrowprops=dict(arrowstyle="<->",color="#666"));a.text(-2.5,-3.1,"5 cm",ha="center",fontsize=14)
ax[0].plot([-5,-5],[-2.16,2.16],color=O,lw=4)
for y in np.linspace(-1.9,1.9,8): ax[0].annotate("",(-.1,y),(-4.9,y),arrowprops=dict(arrowstyle="->",color=O,lw=1.5))
for t in np.radians(np.arange(0,360,24)):
    ax[1].annotate("",(-5+1.4*np.cos(t),1.4*np.sin(t)),(-5,0),arrowprops=dict(arrowstyle="->",color="#bbb",lw=1.3))
for y in (-2.1,-1.05,0,1.05,2.1): ax[1].annotate("",(-.05,y),(-5,0),arrowprops=dict(arrowstyle="->",color=O,lw=1.5))
ax[1].plot(-5,0,"o",color=O,ms=11); save(f,"sources")
# maps
cm=LinearSegmentedColormap.from_list("b",["#eef6ff","#cce3fd","#84b9f3","#338ced","#1757ac","#0b2f63"])
f,ax=plt.subplots(1,2,figsize=(12.4,5.4),layout="constrained")
for a,n,t in zip(ax,("OLD_flood_1M_s1","OLD_point_10M_s1"),("Flood source (10⁶ histories)","Point source (10⁷ histories)")):
    d=load(n); z=d["normalized_to_own_mean"].reshape(24,24); print(n,z.min(),z.max(),d["heating_eV_per_source"].mean())
    im=a.imshow(z,origin="lower",extent=[-21.6,21.6]*2,cmap=cm,vmin=.68,vmax=1.26);a.grid(False)
    a.set_title(t,weight="bold",fontsize=16);a.set_xlabel("x (mm)");a.set_ylabel("y (mm)")
f.colorbar(im,ax=ax,shrink=.9,label="Energy deposition / array mean"); save(f,"maps")
# radial
def style(a): a.axhline(1,color="#999",lw=1,ls="--");a.set_xlabel("Distance from array center (mm)");a.set_ylabel("Energy deposition / array mean");a.set_xlim(0,30)
f,a=plt.subplots(figsize=(7.4,5));style(a)
for n,c,l,m in ((["OLD_flood_1M_s1","flood_1M_s2"],B,"Flood",'o'),(["OLD_point_10M_s1"],O,"Point",'s')):
    y,e=prof(n);print(l,y,e);a.errorbar(mid,y,e,color=c,marker=m,ms=8,lw=2,capsize=3,label=l+" source")
a.legend(); save(f,"radial")
f,a=plt.subplots(figsize=(7.4,5));style(a)
for n,c,l,m,dx in (("OLD_flood_1M_s1 flood_1M_s2",B,"24×24 array",'o',-.35),("guard_1M_s1 guard_1M_s2",O,"Guard ring, same beam",'s',0),("guardwide_1M_s1 guardwide_1M_s2",A,"Guard ring, wider beam",'D',.35)):
    y,e=prof(n.split());print(l,y,e);a.errorbar(mid+dx,y,e,color=c,marker=m,ms=8,lw=2,capsize=3,label=l)
a.set_ylim(.92,1.045);a.legend(loc="lower left"); save(f,"guard")
# ideal spectra
f,ax=plt.subplots(1,2,figsize=(12.6,4.7),layout="constrained")
for a,p,t,ces,pk in ((ax[0],"Cs137/G4_geometry/cs137","Cs-137",[(478,"478")],[662]),(ax[1],"Na22/G4_geometry/na22","Na-22",[(341,"341"),(1062,"1062")],[511,1275])):
    d=np.genfromtxt(f"{R}/Energy_Spectra/{p}_g4_geometry_1M.csv",delimiter=",",skip_header=1)
    n=(len(d)//5)*5; y=d[:,1].copy();y[0]=np.nan; y=y[:n].reshape(-1,5); y=np.where(np.isnan(y).any(1),np.nan,y.sum(1))
    x=np.arange(len(y))*5+2.5; y[y==0]=np.nan
    a.step(x,y,where="mid",color=B,lw=1.5);a.set_yscale("log");a.set_ylim(1e-5,.6);a.set_title(t,weight="bold",fontsize=16)
    a.set_xlabel("Deposited energy (keV)");a.set_ylabel("Probability / photon / 5 keV")
    for c,l in ces: a.axvline(c,color="#777",ls="--",lw=1.2);a.text(c-8,.011 if t=="Na-22" else .02,f"Compton edge\n{l} keV",ha="right",fontsize=12.5,color="#444")
    for q in pk: a.text(q,.13 if q!=1275 else .05,f"{q} keV",ha="center",fontsize=13,weight="bold",color="#222")
save(f,"spectra")
# G4
d=np.genfromtxt(H+"/na22_openmc_g4_5keV.csv",delimiter=",")
f,a=plt.subplots(figsize=(7.8,5))
a.step(d[:,0],d[:,2],where="post",color=O,lw=1.8,label="Geant4 (with optics + SiPM)")
a.step(d[:,0],d[:,1],where="post",color=B,lw=1.8,label="OpenMC (Gaussian broadening)")
a.set_xlim(0,1500);a.set_ylim(0);a.set_xlabel("Energy (keV)");a.set_ylabel("Counts / 5 keV");a.legend(loc="upper right");save(f,"g4")
