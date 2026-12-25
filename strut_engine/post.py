import sys,json,glob,os,subprocess,numpy as np,pyvista as pv
pv.OFF_SCREEN=True
name=sys.argv[1]; case=f"runs/{name}"; meta=json.load(open(f"{case}/meta.json")); s=meta["s"]; g=meta["geom"]
p_inf=meta["p0"]; T_inf=meta["T0"]; U_inf=meta["U0"]; Ru=8314.462; W={"H2":2.016,"O2":31.998,"H2O":18.015,"N2":28.014}
OUT=os.path.abspath('out'); os.chdir(case)
subprocess.run("source ${FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc} > /dev/null 2>&1; rm -rf VTK; foamToVTK -latestTime -fields '(p T U H2 O2 H2O N2)' >/dev/null 2>&1",shell=True,executable="/bin/bash")
vd=sorted(glob.glob("VTK/*/"))[-1]
m=pv.read(vd+"internal.vtu"); thick=0.01*s
def Rmix(Y): return Ru*sum(Y[k]/W[k] for k in W)
def fields(d):
    Y={k:d[k] for k in W}; R=Rmix(Y); T=d["T"]; p=d["p"]; rho=p/(R*T); U=d["U"]; return Y,R,T,p,rho,U
def patch(nm):
    q=pv.read(vd+f"boundary/{nm}.vtp"); a=q.compute_cell_sizes()["Area"]; n=q.compute_normals(cell_normals=True,point_normals=False)["Normals"]
    d={k:q.cell_data[k] for k in list(W)+["T","p","U"]}; return a/thick,n,d
def flux(nm):
    a,n,d=patch(nm); Y,R,T,p,rho,U=fields(d); un=np.sum(U*n,axis=1)
    mdot=np.sum(rho*un*a); mom=np.sum((rho*U[:,0]*un+(p-p_inf)*n[:,0])*a); return mdot,mom,a,n,d
res={"name":name,"scale":s,"kind":meta["kind"],"M0":meta["M0"],"alt_km":meta["alt"],"cells":meta["cells"]}
mom=0; mdots={}
comp={}
for nm in ("inlet","top","outlet","fuel"):
    try: md,mo,*_=flux(nm); mdots[nm]=md; mom+=mo; comp[nm]=mo
    except Exception as e: mdots[nm]=0.0
res["mdot_in_inlet"]=-mdots["inlet"]; res["mdot_top"]=mdots["top"]; res["mdot_out"]=mdots["outlet"]; mf=-mdots["fuel"]; res["mdot_fuel"]=mf
res["thrust_components"]=comp; res["thrust_per_m"]=mom; res["thrust_per_m_over_s"]=mom/s
res["Isp_s"]=mom/(mf*9.80665) if mf>0 else None
a,n,d=patch("outlet"); Y,R,T,p,rho,U=fields(d); un=np.sum(U*n,axis=1); mdl=rho*un*a
res["outlet"]=dict(T_avg=float(np.sum(T*mdl)/mdl.sum()),p_avg=float(np.sum(p*a)/a.sum()),u_avg=float(np.sum(U[:,0]*mdl)/mdl.sum()),
  M_avg=float(np.sum(np.linalg.norm(U,axis=1)/np.sqrt(1.4*R*T)*mdl)/mdl.sum()),Tmax=float(T.max()),height=float(a.sum()))
res["mdot_H2_out"]=float(np.sum(mdl*Y["H2"])); res["mdot_H2O_out"]=float(np.sum(mdl*Y["H2O"]))
res["eta_comb"]=float(1-res["mdot_H2_out"]/mf) if mf>0 else None
def station(x0,N=900):
    ys=np.linspace(m.bounds[2]+1e-6,m.bounds[3]-1e-6,N); pts=pv.PolyData(np.column_stack([np.full(N,x0),ys,np.full(N,thick/2)]))
    sm=pts.sample(m); ok=sm["vtkValidPointMask"]>0; dy=ys[1]-ys[0]
    d={k:np.asarray(sm[k])[ok] for k in list(W)+["T","p","U"]}; Y,R,T,p,rho,U=fields(d); L=np.full(ok.sum(),dy)
    mdl=rho*U[:,0]*L; Mn=np.linalg.norm(U,axis=1)/np.sqrt(1.4*R*T); p0=p*(1+0.2*Mn**2)**3.5; mt=mdl.sum()
    ZH=Y["H2"]+Y["H2O"]*W["H2"]/W["H2O"]; Zst=0.0283; Zr=np.where(ZH<=Zst,ZH,Zst*(1-ZH)/(1-Zst))
    return dict(x=x0,mdot=float(mt),M=float(np.sum(Mn*mdl)/mt),T=float(np.sum(T*mdl)/mt),p=float(np.sum(p*L)/L.sum()),p0=float(np.sum(p0*mdl)/mt),
      mix=float(np.sum(Zr*mdl)/max(np.sum(ZH*mdl),1e-30)),Hz=float(np.sum(ZH*mdl)),height=float(L.sum()))
xL=g["xL"]*s
res["entry"]=station(xL+0.04*s)
res["p0_rec"]=res["entry"]["p0"]/(p_inf*(1+0.2*meta["M0"]**2)**3.5)
res["capture_ratio"]=res["entry"]["mdot"]/(p_inf/(287*T_inf)*U_inf*g["yL"]*s)
xe=float(m.bounds[1]); 
res["stations"]=[station(x) for x in np.linspace(xL+0.1*s,xe-0.01*s,6)]
json.dump(res,open(f"{OUT}/{name}.json","w"),indent=1,default=float)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.tri as mtri
c=m.cell_centers().points; Y,R,T,p,rho,U=fields(m.cell_data); Mn=np.linalg.norm(U,axis=1)/np.sqrt(1.4*R*T)
x=c[:,0]/s; y=c[:,1]/s; tri=mtri.Triangulation(x,y)
tt=tri.triangles; ed=np.max(np.hypot(x[tt]-x[np.roll(tt,1,axis=1)],y[tt]-y[np.roll(tt,1,axis=1)]),axis=1); tri.set_mask(ed>0.05)
fl=[("Mach",Mn,"turbo"),("Temperature [K]",T,"inferno"),("H2 mass fraction",Y["H2"],"viridis"),("H2O mass fraction",Y["H2O"],"magma"),("Pressure [kPa]",p/1e3,"plasma")]
fig,ax=plt.subplots(len(fl),1,figsize=(11,2.1*len(fl)),dpi=110)
for a_,(t_,v,cm) in zip(ax,fl):
    h=a_.tricontourf(tri,v,40,cmap=cm); plt.colorbar(h,ax=a_,pad=0.01); a_.set_title(t_,fontsize=9,loc="left"); a_.set_aspect("equal"); a_.set_ylabel("y/s [m]",fontsize=7); a_.tick_params(labelsize=7)
ax[-1].set_xlabel("x / s  [m, scaled to full size]",fontsize=8); plt.tight_layout(); plt.savefig(f"{OUT}/{name}_contours.png"); plt.close()
print(json.dumps(res,indent=1,default=float)[:2500])
