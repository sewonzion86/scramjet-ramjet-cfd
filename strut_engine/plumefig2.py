import sys,glob,json,subprocess,numpy as np,pyvista as pv,matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
name=sys.argv[1]; case=f"runs/plume2_{name}"; tag=name; pm=json.load(open(case+"/pmeta.json"))
subprocess.run(f"source ${{FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}} > /dev/null 2>&1; cd {case}; rm -rf VTK; foamToVTK -latestTime -fields '(p T U)' >/dev/null 2>&1",shell=True,executable="/bin/bash")
vd=sorted(glob.glob(case+"/VTK/*/"))[-1]; m=pv.read(vd+"internal.vtu"); c=m.cell_centers().points; d=m.cell_data
R=287.0; T=d["T"]; p=d["p"]; U=d["U"]
Mn=np.linalg.norm(U,axis=1)/np.sqrt(1.4*R*T); rho=p/(R*T)
x=c[:,0]/pm["H"]; y=(c[:,1]-(pm["yb"]+pm["yt"])/2)/pm["H"]
tri=mtri.Triangulation(x,y); tt=tri.triangles; ed=np.max(np.hypot(x[tt]-x[np.roll(tt,1,axis=1)],y[tt]-y[np.roll(tt,1,axis=1)]),axis=1); tri.set_mask(ed>0.3)
xi=np.linspace(0,x.max(),1400); yi=np.linspace(-1.6,1.6,640); XI,YI=np.meshgrid(xi,yi)
ri=mtri.LinearTriInterpolator(tri,rho)(XI,YI); ri=np.ma.filled(ri,np.nan); gy,gx=np.gradient(ri,yi,xi); g_=np.hypot(gx,gy); sch=np.exp(-12*g_/np.nanpercentile(g_,99.5))
fig,ax=plt.subplots(4,1,figsize=(12,10),dpi=110)
def pl(a,v,t,cm,lv=40):
    h=a.tricontourf(tri,v,lv,cmap=cm); plt.colorbar(h,ax=a,pad=0.01); a.set_title(t,fontsize=9,loc="left"); a.set_ylim(-1.6,1.6); a.set_xlim(0,x.max()); a.tick_params(labelsize=7); a.set_ylabel("(y-yc)/H",fontsize=7)
pl(ax[0],Mn,f"Mach number - still-air exhaust plume, inviscid ({name}, x measured in exit heights H={pm['H']:.3f} m)","turbo")
pl(ax[1],p/1e3,"Static pressure [kPa]","plasma")
pl(ax[2],T,"Temperature [K]","inferno")
ax[3].imshow(np.ma.masked_invalid(sch),extent=[0,x.max(),-1.6,1.6],origin="lower",cmap="gray",aspect="auto",vmin=0,vmax=1); ax[3].set_title("Numerical schlieren (density gradient magnitude): shock diamonds / expansion fans",fontsize=9,loc="left"); ax[3].set_xlabel("x / H  (downstream of nozzle exit)",fontsize=8); ax[3].tick_params(labelsize=7)
plt.tight_layout(); plt.savefig(f"out/plume2_{name}.png"); plt.close(); print("ok")
