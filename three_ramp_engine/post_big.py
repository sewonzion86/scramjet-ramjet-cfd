import sys,json,glob,numpy as np,pyvista as pv,subprocess,re
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib.path import Path
from matplotlib.colors import LogNorm
from scipy.interpolate import griddata
Wm={"H2":2.016,"O2":31.998,"H2O":18.015,"N2":28.014}; pinf=560.
D={}
for name in ("full","dual"):
    case=f"runs/{name}"; m=json.load(open(f"{case}/meta.json")); V={k:np.array(v) for k,v in m['V'].items()}
    f=sorted(glob.glob(f"{case}/VTK/*/internal.vtu"))[-1]; me=pv.read(f).cell_data_to_point_data()
    msk=me.points[:,2]<1e-9; xs,ys=me.points[msk,0],me.points[msk,1]
    Y={k:me[k][msk] for k in Wm}; T=me['T'][msk]; p=me['p'][msk]; U=me['U'][msk][:,:2]
    Rm=8314.462*sum(Y[k]/Wm[k] for k in Wm); a=np.sqrt(1.4*Rm*T); M=np.linalg.norm(U,axis=1)/a; rho=p/(Rm*T)
    ZH=Y['H2']+Y['H2O']*2.016/18.015
    phi=np.clip(ZH/(1-ZH),1e-9,None)/0.0292
    tri=mtri.Triangulation(xs,ys); tr=tri.triangles
    poly=np.array([V[k] for k in('L0','L1','C4','Cf0','Cf1','Cc','Cn','E')]+([] ))
    if name=="dual": poly=np.array([V[k] for k in('L0','L1','C4','Cf0','Cf1','Cs0','Cs1','Cc','Cn','E')])
    el=np.max(np.hypot(xs[tr]-np.roll(xs[tr],1,1),ys[tr]-np.roll(ys[tr],1,1)),1)
    tc=np.c_[xs[tr].mean(1),ys[tr].mean(1)]; tri.set_mask(Path(poly).contains_points(tc)|(el>0.08))
    body=[V[k] for k in('R0','R1','R2','Rl','R4','Rf0','Rf1','Rc','Rn')]+[np.array([V['Rn'][0],-0.1]),np.array([0,-0.1])]
    if name=="dual": body=[V[k] for k in('R0','R1','R2','Rl','R4','Rf0','Rf1','Rs0','Rs1','Rc','Rn')]+[np.array([V['Rn'][0],-0.1]),np.array([0,-0.1])]
    gx=np.arange(0,2.31,0.001); gy=np.arange(0,1.06,0.001); GX,GY=np.meshgrid(gx,gy)
    R=griddata((xs,ys),rho,(GX,GY),method='linear'); gr=np.hypot(*np.gradient(R,0.001,axis=(1,0)))
    ok=~np.isnan(R)&~Path(poly).contains_points(np.c_[GX.ravel(),GY.ravel()]).reshape(GX.shape)
    sch=np.where(ok,np.log10(1+gr/ np.nanmax(R)*150),np.nan)
    D[name]=dict(V=V,tri=tri,msk=msk,fields=dict(M=M,T=T,p=p/pinf,H2=Y['H2'],H2O=Y['H2O'],ZH=ZH,phi=phi),body=body,poly=poly,sch=(GX,GY,sch))
    stoich=None
def deco(ax,d,xl,yl):
    ax.fill([b[0] for b in d['body']],[b[1] for b in d['body']],color="0.3",zorder=5); ax.fill(d['poly'][:,0],d['poly'][:,1],color="0.3",zorder=5)
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal")
def draw(ax,d,k,xl,yl):
    f=d['fields'].get(k); tri=d['tri']
    if k=="M": c=ax.tricontourf(tri,f,levels=np.linspace(0,5.2,66),cmap="turbo",extend="both"); lab="Mach"
    elif k=="T": c=ax.tricontourf(tri,f,levels=np.linspace(200,2800,66),cmap="inferno",extend="both"); lab="T [K]"
    elif k=="p": c=ax.tricontourf(tri,f,levels=np.geomspace(0.5,40,60),cmap="viridis",extend="both"); c.set_norm(LogNorm(0.5,40)); lab="p/p_inf (log)"
    elif k=="ZH": c=ax.tricontourf(tri,np.clip(f,1e-4,None),levels=np.geomspace(1e-4,0.3,60),cmap="plasma",extend="both"); c.set_norm(LogNorm(1e-4,0.3)); lab="fuel-origin H mass fraction (log)"
    elif k=="H2": c=ax.tricontourf(tri,np.clip(f,1e-5,None),levels=np.geomspace(1e-5,1,60),cmap="viridis",extend="both"); c.set_norm(LogNorm(1e-5,1)); lab="Y_H2 unburned (log)"
    elif k=="H2O": c=ax.tricontourf(tri,f,levels=np.linspace(0,0.3,61),cmap="magma",extend="both"); lab="Y_H2O"
    elif k=="sch":
        GX,GY,S=d['sch']; c=ax.pcolormesh(GX,GY,S,cmap="gray_r",vmin=0,vmax=np.nanpercentile(S,99.5),shading="auto",rasterized=True); lab="log schlieren"
    deco(ax,d,xl,yl); return c,lab
for name,d in D.items():
    fig,axs=plt.subplots(3,1,figsize=(14,14)); 
    for ax,k in zip(axs,("M","p","sch")):
        c,lab=draw(ax,d,k,(0,2.3),(0,1.05)); plt.colorbar(c,ax=ax,label=lab,fraction=0.035,pad=0.01); ax.set_title(f"{name}: {lab}, full flowpath, 12 ms",fontsize=10)
    plt.tight_layout(); plt.savefig(f"out/{name}_big_full.png",dpi=140); plt.close()
    fig,axs=plt.subplots(3,2,figsize=(18,13)); axs=axs.ravel()
    for ax,k in zip(axs,("M","T","ZH","H2","H2O","sch")):
        c,lab=draw(ax,d,k,(1.3,2.35),(0.45,1.05)); plt.colorbar(c,ax=ax,label=lab,fraction=0.035,pad=0.01); ax.set_title(f"{name}: {lab}, combustor + nozzle + exit",fontsize=10)
    plt.tight_layout(); plt.savefig(f"out/{name}_big_zoom.png",dpi=140); plt.close()
fig,axs=plt.subplots(2,2,figsize=(18,9)); axs=axs.ravel()
for i,k in enumerate(("ZH","T")):
    for j,name in enumerate(("full","dual")):
        ax=axs[2*i+j]; c,lab=draw(ax,D[name],k,(1.3,2.35),(0.45,1.05)); plt.colorbar(c,ax=ax,label=lab,fraction=0.035,pad=0.01); ax.set_title(f"{'baseline' if name=='full' else 'dual-wall'}: {lab}",fontsize=10)
plt.tight_layout(); plt.savefig("out/compare_mixing.png",dpi=140); plt.close()
for n,d in D.items(): print(n,"domain x max",d['tri'].x.max(), "ZH range",d['fields']['ZH'].max())
