import sys,json,glob,re,subprocess,numpy as np,pyvista as pv
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib.path import Path
name=sys.argv[1]; case=f"runs/{name}"; m=json.load(open(f"{case}/meta.json")); V={k:np.array(v) for k,v in m['V'].items()}
pinf,Tinf,Uinf=560.,236.9,1542.8; g=1.4
th=np.radians(sum(m['ths'])); ax=np.array([np.cos(th),np.sin(th)]); nn=np.array([-np.sin(th),np.cos(th)])
times=sorted([float(x) for x in subprocess.run(f"ls {case}",shell=True,capture_output=True,text=True).stdout.split() if re.match(r"^[0-9.]+(e-?[0-9]+)?$",x) and float(x)>0])
t=times[-1]
subprocess.run(f"source ${{FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}} > /dev/null 2>&1; cd {case}; rm -rf VTK; foamToVTK -time {t:g} -fields '(p T U H2 O2 H2O N2)' >/dev/null 2>&1",shell=True,executable="/bin/bash")
f=[x for x in glob.glob(f"{case}/VTK/*/internal.vtu") if not x.endswith("_0/internal.vtu")][-1]
cm=pv.read(f); me=cm.cell_data_to_point_data()
Wm={"H2":2.016,"O2":31.998,"H2O":18.015,"N2":28.014}
def thermo(d):
    Rm=8314.462*sum(d[k]/Wm[k] for k in Wm); return Rm
def station(a,b,n=240):
    ts=np.linspace(0.003,0.997,n); P=np.array([a+(b-a)*x for x in ts]); L=np.linalg.norm(b-a)
    s=pv.PolyData(np.c_[P,np.full(n,0.005)]).sample(me); ok=s['vtkValidPointMask']>0
    d={k:s[k] for k in Wm}; Rm=thermo(d); T=s['T'];p=s['p'];U=s['U'][:,:2]
    rho=p/(Rm*T); un=U@ax; cp_=1005.0; gam=1.4; M=np.linalg.norm(U,axis=1)/np.sqrt(gam*Rm*T)
    w=(rho*un)[ok]; dl=L/n; mdot=float(w.sum()*dl)
    mw=lambda q:float((q[ok]*w).sum()/w.sum())
    S=float(((rho*un**2+p)[ok]).sum()*dl)
    return dict(mdot=mdot,M=mw(M),p_ratio=mw(p)/pinf,T=mw(T),Tmax=float(T[ok].max()),Y_H2=mw(d['H2']),Y_H2O=mw(d['H2O']),mdot_H2=float((rho*un*d['H2'])[ok].sum()*dl),mdot_H2O=float((rho*un*d['H2O'])[ok].sum()*dl),S=S)
out=dict(time=t)
out['capture']=station(V['Rl'],V['L0']); out['iso_exit']=station(V['R4'],V['C4']); out['comb_exit']=station(V['Rc'],V['Cc']); out['nozzle_exit']=station(V['Rn'],V['Cn'])
fuel_slot=0.002; Uf=1203.0; 
ideal=(560/(287*236.9))*Uinf*m['yl']; out['ideal_mdot']=ideal; out['capture_ratio']=out['capture']['mdot']/ideal
mH2in=out['comb_exit']['mdot_H2']
Hout=out['nozzle_exit']['mdot_H2']+out['nozzle_exit']['mdot_H2O']*2.016/18.015
out['mdot_H_out_as_H2']=Hout
mf=Hout-(out['capture']['mdot']*0)
out['mdot_fuel_est']=mf
out['phi_est']=mf/(0.0292*out['capture']['mdot']) if mf>0 else None
out['eta_comb_nozzle']=1-out['nozzle_exit']['mdot_H2']/mf if mf>0 else None
out['eta_comb_combexit']=1-out['comb_exit']['mdot_H2']/mf if mf>0 else None
out['stream_thrust_ratio']=out['nozzle_exit']['S']/out['capture']['S']
json.dump(out,open(f"out/{name}_full.json","w"),indent=1)
x=me.points[:,0];y=me.points[:,1]; msk=me.points[:,2]<1e-9; xs,ys=x[msk],y[msk]
U=me['U'][:,:2]; T=me['T']; p=me['p']; Y={k:me[k] for k in Wm}; Rm=thermo(Y); a=np.sqrt(1.4*Rm*T); Mach=np.linalg.norm(U,axis=1)/a
tri=mtri.Triangulation(xs,ys); tr=tri.triangles
el=np.max(np.hypot(xs[tr]-np.roll(xs[tr],1,1),ys[tr]-np.roll(ys[tr],1,1)),1)
poly=np.array([V[k] for k in('L0','L1','C4','Cf0','Cf1','Cc','Cn','E')])
tc=np.c_[xs[tr].mean(1),ys[tr].mean(1)]
tri.set_mask(Path(poly).contains_points(tc)|(el>0.08))
def pan(ax_,fld,title,cmap,lv,cb):
    c=ax_.tricontourf(tri,fld[msk],levels=lv,cmap=cmap,extend="both"); ax_.set_title(title,fontsize=10); ax_.set_aspect("equal"); ax_.set_xlim(0.6,2.3); ax_.set_ylim(0.1,1.05)
    body=[V[k] for k in('R0','R1','R2','Rl','R4','Rf0','Rf1','Rc','Rn')]+[np.array([V['Rn'][0],-0.1]),np.array([0,-0.1])]
    ax_.fill([b[0] for b in body],[b[1] for b in body],color="0.35",zorder=5); ax_.fill(poly[:,0],poly[:,1],color="0.35",zorder=5)
    plt.colorbar(c,ax=ax_,label=cb,fraction=0.025,pad=0.01)
fig,axs=plt.subplots(4,1,figsize=(10,15))
pan(axs[0],Mach,"Mach number",'turbo',np.linspace(0,5.2,53),"M")
pan(axs[1],T,"Temperature","inferno",np.linspace(200,3000,57),"T [K]")
pan(axs[2],Y['H2'],"Hydrogen mass fraction","viridis",np.linspace(0,1,51),"Y_H2")
pan(axs[3],Y['H2O'],"Water-vapour mass fraction","magma",np.linspace(0,0.3,61),"Y_H2O")
plt.tight_layout(); plt.savefig(f"out/{name}_full_contours.png",dpi=105); plt.close()
fig,ax_=plt.subplots(figsize=(9,3.6))
def wall(a,b,off,lab):
    ts=np.linspace(0.003,0.997,300); P=np.array([a+(b-a)*x for x in ts])+off; Ln=np.linalg.norm(b-a)
    return ts*Ln,pv.PolyData(np.c_[P,np.full(300,0.005)]).sample(me)['p']/pinf
for a_,b_ in [(V['R4'],V['Rf0']),(V['Rf1'],V['Rc']),(V['Rc'],V['Rn'])]:
    d=(b_-a_)/np.linalg.norm(b_-a_); n_=np.array([-d[1],d[0]]); s0=(a_-V['R4'])@ax
    ss,pp=wall(a_,b_,0.0008*n_,""); ax_.plot(ss+s0,pp,color="C0")
ax_.set_xlabel("axial distance from isolator exit [m]");ax_.set_ylabel("floor p/p_inf");ax_.grid(alpha=.3);ax_.set_title("Floor pressure in combustor and nozzle")
plt.tight_layout();plt.savefig(f"out/{name}_full_wallp.png",dpi=110)
print(json.dumps({k:out[k] for k in out if k not in('time',)},indent=1)[:3000])
