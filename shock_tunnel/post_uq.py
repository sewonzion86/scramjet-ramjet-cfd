import sys,glob,json,subprocess,numpy as np,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt,matplotlib.tri as mtri,pyvista as pv
from matplotlib.colors import LogNorm
from geo_uq import build
name=sys.argv[1]; case=f"runs/{name}"; meta=json.load(open(f"{case}/meta.json")); V,g=build(meta['side'])
from inflow import engine
E=engine(meta['Minf']); q=0.5*1.4*E['pinf']*meta['Minf']**2
subprocess.run(f"source ${{FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}} > /dev/null 2>&1; cd {case}; rm -rf VTK; foamToVTK -latestTime -fields '(p T U H2 H O O2 OH H2O HO2 H2O2 N2 Qdot)' >/dev/null 2>&1",shell=True,executable="/bin/bash")
vd=sorted(glob.glob(f"{case}/VTK/*/internal.vtu"))[-1]; m=pv.read(vd); C=m.cell_centers().points[:,:2]; cd=m.cell_data
p=cd['p']; T=cd['T']; U=cd['U'][:,:2]
Y={s:cd[s] for s in "H2 H O O2 OH H2O HO2 H2O2 N2".split()}
W=dict(H2=2.016,H=1.008,O=16,O2=32,OH=17.008,H2O=18.016,HO2=33,H2O2=34.01,N2=28.01)
Wm=1/sum(Y[s]/W[s] for s in W); rho=p*Wm/(8314.46*T); a=np.sqrt(1.4*8314.46/Wm*T); M=np.hypot(*U.T)/a
res=dict(name=name)
vol=m.compute_cell_sizes(length=False,area=False,volume=True).cell_data['Volume']
xu=np.unique(np.round(C[:,0],7))
def station(x0):
    xc=xu[np.argmin(np.abs(xu-x0))]; s=np.abs(C[:,0]-xc)<1e-6; dxc=np.median(np.diff(xu)); ys=C[s,1]; o=np.argsort(ys)
    f=lambda a_:a_[s][o]; dy=f(vol)/(0.01*dxc); rr=f(rho)*f(U[:,0]); mdot=np.sum(rr*dy)
    out=dict(x=float(xc),mdot=float(mdot),M=float(np.sum(f(M)*rr*dy)/mdot),T=float(np.sum(f(T)*rr*dy)/mdot),p=float(np.sum(f(p)*dy)/np.sum(dy)))
    out['H2flux']=float(np.sum(rr*f(Y['H2'])*dy)); YH=Y['H2']+Y['H']+Y['OH']*1.008/17.008+Y['H2O']*2.016/18.016+Y['HO2']*1.008/33.0+Y['H2O2']*2.016/34.01; out['eta']=float(1-np.sum(rr*f(Y['H2'])*dy)/np.sum(rr*f(YH)*dy)); out['H2O']=float(np.sum(rr*f(Y['H2O'])*dy)/mdot); out['OHmax']=float(f(Y['OH']).max()); out['Tmax']=float(f(T).max()); return out
Lin,Lc,Lt=g['Lin'],g['Lc'],0.7549
st={k:station(x) for k,x in dict(inlet_end=Lin+0.002,comb_mid=Lin+Lc/2,comb_end=Lin+Lc-0.002,exit=Lt-0.004).items()}
res['stations']=st; res['Tmax']=float(T.max()); res['OHmax']=float(Y['OH'].max()); res['H2Omax']=float(Y['H2O'].max()); res['meta']=meta
fl=pv.read(sorted(glob.glob(f"{case}/VTK/*/boundary/floor.vtp"))[-1]); fx=fl.cell_centers().points[:,0]; fp=fl.cell_data['p']; o=np.argsort(fx)
res['cp_floor']=[fx[o].tolist(),((fp[o]-E['pinf'])/q).tolist()]
rf=pv.read(sorted(glob.glob(f"{case}/VTK/*/boundary/roof.vtp"))[-1]); rx=rf.cell_centers().points[:,0]; rp=rf.cell_data['p']; o2=np.argsort(rx); res['cp_roof']=[rx[o2].tolist(),((rp[o2]-E['pinf'])/q).tolist()]
json.dump(res,open(f"out/{name}.json","w"))
tri=mtri.Triangulation(C[:,0],C[:,1]); xs,ys=C[:,0],C[:,1]
ym=ys[tri.triangles].mean(1); xm=xs[tri.triangles].mean(1)
def yb(x):  return np.interp(x,[V[k][0] for k in('P0','P1','P1b','P2','P3','P4')],[V[k][1] for k in('P0','P1','P1b','P2','P3','P4')])
tri.set_mask((ym<yb(xm)-1e-6)|(ym>g['hin']+1e-6)|(np.array([np.ptp(ys[t]) for t in tri.triangles])>0.02))
flds=[("Mach number",M,"turbo",None),("Temperature [K]",T,"inferno",None),("p / p_inf",p/E['pinf'],"viridis",LogNorm()),("H2 mass fraction",Y['H2'],"magma",None),("OH mass fraction",Y['OH'],"plasma",None),("H2O mass fraction",Y['H2O'],"YlGnBu",None)]
fig,axs=plt.subplots(len(flds),1,figsize=(15,15))
for ax,(t_,f_,cm,nm) in zip(axs,flds):
    kw=dict(levels=40,cmap=cm)
    if nm is not None: kw=dict(levels=np.geomspace(max(f_.min(),1e-2),f_.max(),40),cmap=cm,norm=nm,extend='both')
    cs=ax.tricontourf(tri,f_,**kw); plt.colorbar(cs,ax=ax,pad=0.01,aspect=12).ax.tick_params(labelsize=7)
    ax.plot([V[k][0] for k in('P0','P1','P1b','P2','P3','P4')],[V[k][1] for k in('P0','P1','P1b','P2','P3','P4')],"k",lw=1.2); ax.hlines(g['hin'],0,Lt,"k",lw=1.2)
    ax.set_aspect("equal"); ax.set_title(t_,fontsize=9); ax.tick_params(labelsize=7)
fig.suptitle(f"{name}: flight M{meta['Minf']:g} -> engine inflow M{meta['M2']:.2f}, {meta['side']} slice",fontsize=11); plt.tight_layout(); plt.savefig(f"out/{name}_fields.png",dpi=110)
print(json.dumps({k:(v if not isinstance(v,dict) else {kk:round(vv,4) if isinstance(vv,float) else vv for kk,vv in v.items()}) for k,v in res['stations'].items()},indent=0)[:1500]); print("Tmax",res['Tmax'],"OHmax",res['OHmax'],"H2Omax",res['H2Omax'])
