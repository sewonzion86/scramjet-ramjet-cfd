import sys,glob,json,numpy as np,pyvista as pv,matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
W={"H2":2.016,"O2":31.998,"H2O":18.015,"N2":28.014}
def go(name,exitfrac=0.40):
    case=f"runs/{name}"; meta=json.load(open(case+"/meta.json")); s=meta["s"]
    vd=sorted(glob.glob(case+"/VTK/*/"))[-1]; m=pv.read(vd+"internal.vtu")
    c=m.cell_centers().points; d=m.cell_data; Y={k:d[k] for k in W}; R=8314.462*sum(Y[k]/W[k] for k in W)
    T=d["T"]; p=d["p"]; U=d["U"]; Mn=np.linalg.norm(U,axis=1)/np.sqrt(1.4*R*T)
    x=c[:,0]/s; y=c[:,1]/s; xe=x.max(); x0=xe*(1-exitfrac)
    sel=x>=x0; tri=mtri.Triangulation(x[sel],y[sel]); tt=tri.triangles; xs=x[sel];ys=y[sel]
    ed=np.max(np.hypot(xs[tt]-xs[np.roll(tt,1,axis=1)],ys[tt]-ys[np.roll(tt,1,axis=1)]),axis=1); tri.set_mask(ed>0.05)
    fig=plt.figure(figsize=(12,9),dpi=110); gs=fig.add_gridspec(4,2,height_ratios=[1,1,1,1.25])
    fl=[("Mach number + streamlines",Mn[sel],"turbo"),("Temperature [K]",T[sel],"inferno"),("H2O mass fraction",Y["H2O"][sel],"magma")]
    xi=np.linspace(xs.min(),xs.max(),400); yi=np.linspace(ys.min(),ys.max(),160); XI,YI=np.meshgrid(xi,yi)
    for i,(t_,v,cm) in enumerate(fl):
        a=fig.add_subplot(gs[i,:]); h=a.tricontourf(tri,v,40,cmap=cm); plt.colorbar(h,ax=a,pad=0.01); a.set_title(t_+f"  ({name}, exit region, x/s from {x0:.2f} m)",fontsize=9,loc="left"); a.set_aspect("auto"); a.tick_params(labelsize=7)
        if i==0:
            ux=mtri.LinearTriInterpolator(tri,U[sel][:,0])(XI,YI); uy=mtri.LinearTriInterpolator(tri,U[sel][:,1])(XI,YI)
            a.streamplot(xi,yi,np.ma.filled(ux,0),np.ma.filled(uy,0),color="white",linewidth=0.6,density=2.2,arrowsize=0.6)
    q=pv.read(vd+"boundary/outlet.vtp"); cc=q.cell_centers().points[:,1]/s; o=np.argsort(cc); dd=q.cell_data
    Yo={k:dd[k] for k in W}; Ro=8314.462*sum(Yo[k]/W[k] for k in W); To=dd["T"]; po=dd["p"]; Uo=dd["U"]; Mo=np.linalg.norm(Uo,axis=1)/np.sqrt(1.4*Ro*To)
    ax=[fig.add_subplot(gs[3,0]),fig.add_subplot(gs[3,1])]
    ax[0].plot(Mo[o],cc[o],label="Mach"); ax[0].set_xlabel("Mach"); ax0=ax[0].twiny(); ax0.plot(To[o],cc[o],"r",label="T"); ax0.set_xlabel("T [K]",color="r")
    ax[0].set_ylabel("y/s [m]  (outlet plane)"); ax[0].set_title("Exit-plane profiles: Mach (blue), T (red)",fontsize=9)
    ax[1].plot(Uo[o,0],cc[o]); ax[1].set_xlabel("u [m/s]"); a2=ax[1].twiny(); a2.plot(Yo["H2O"][o],cc[o],"m"); a2.set_xlabel("Y H2O",color="m"); ax[1].set_title("Exit-plane profiles: u (blue), H2O (magenta)",fontsize=9)
    plt.tight_layout(); plt.savefig(f"out/{name}_exit.png"); plt.close()
for n in sys.argv[1:]: go(n); print(n)
