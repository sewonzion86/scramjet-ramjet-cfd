import json,numpy as np,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
m=json.load(open("runs/dualp/meta.json")); V={k:np.array(v) for k,v in m['V'].items()}
fig,ax=plt.subplots(figsize=(14,6.6))
def line(keys,c,lw=2.2,lab=None,ls="-"):
    P=np.array([V[k] for k in keys]); ax.plot(P[:,0],P[:,1],c=c,lw=lw,label=lab,ls=ls)
line(['R0','R1','R2','Rl'],"k",3,"ramps (wall)")
line(['Rl','Rm','R4','Rf0'],"k",3); line(['Rf1','Rs0'],"k",3); line(['Rs1','Rc','Rn','Rb'],"k",3)
line(['L0','L1','C4','Cf0'],"tab:brown",3,"cowl inner (wall)"); line(['Cf1','Cs0'],"tab:brown",3); line(['Cs1','Cc','Cn','E','L0'],"tab:brown",3)
line(['Rf0','Rf1'],"tab:red",5,"floor H2 slot (sonic, 45 deg)"); line(['Cs0','Cs1'],"tab:orange",5,"cowl H2 slot (dual case only)")
line(['A0','T0','W0','W1','W2','W3','TR','TRp','Ep','Cp','Rp','Rbp','Rb'],"tab:blue",1.4,"far-field / outflow boundary",ls="--")
line(['A0','R0'],"tab:green",3,"symmetry plane")
line(['Rn','Cn'],"gray",1.2,"nozzle exit plane",ls=":")
ax.plot([V['Rb'][0],V['Rb'][0]],[V['Rb'][1],V['Rn'][1]],c="k",lw=3)
for k,t,off in (("R0","leading edge (0,0)",(-0.02,0.07)),("Rl","lip",(0.0,-0.09)),("R4","isolator exit",(0.0,-0.12)),("Rn","nozzle exit",(0.0,-0.13))):
    ax.annotate(t,V[k],V[k]+np.array(off),fontsize=8,arrowprops=dict(arrowstyle="-",lw=.6),ha="center")
ax.text(0.2,0.12,"ramp 1: 7.6 deg",fontsize=8); ax.text(0.58,0.31,"ramp 2: 7.0 deg",fontsize=8,rotation=14); ax.text(0.92,0.42,"ramp 3: 9.4 deg",fontsize=8,rotation=24)
ax.text(1.05,0.78,"isolator\nh = 0.05 m, L = 0.708 m\n(4 deg contraction from 0.058 m)",fontsize=8)
ax.text(1.75,1.12,"combustor L = 0.45 m\ncowl diverges 3 deg",fontsize=8); ax.text(2.0,0.45,"nozzle L = 0.40 m\nfloor -14 deg, cowl +4 deg more",fontsize=8)
ax.text(2.45,0.75,"plume region\n0.55 m",fontsize=8)
ax.set_aspect("equal"); ax.set_xlim(-0.12,3.0); ax.set_ylim(-0.02,1.45); ax.legend(fontsize=7,loc="upper left"); ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]"); ax.grid(alpha=.2)
ax.set_title("Full-engine geometry and boundary patches (2D, 1 cell deep)",fontsize=10)
plt.tight_layout(); plt.savefig("out/geometry.png",dpi=140)
for k in ('R0','R1','R2','Rl','R4','Rf0','Rs0','Rc','Rn','Cn','L0','E','Rp','TR'): print(k,np.round(V[k],4))
