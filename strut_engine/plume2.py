import sys,os,glob,json,shutil,subprocess,numpy as np,pyvista as pv
NP=os.environ.get("NP","2")
name=sys.argv[1]; endT=sys.argv[2] if len(sys.argv)>2 else "4e-3"; static=True; hi=False
src=f"runs/{name}"; meta=json.load(open(src+"/meta.json")); s=meta["s"]
pinf,Tinf,Uinf=meta["p0"],meta["T0"],meta["U0"]
pinf,Tinf,Uinf=meta["p0"],meta["T0"],(0.0 if static else meta["U0"]); case=f"runs/plume2_{name}"; shutil.rmtree(case,ignore_errors=True)
for d in ("0","constant/boundaryData/inlet/0","system"): os.makedirs(f"{case}/{d}")


vd=sorted(glob.glob(src+"/VTK/*/"))[-1]; q=pv.read(vd+"boundary/outlet.vtp"); cc=q.cell_centers().points; o=np.argsort(cc[:,1]); d=q.cell_data
cy=cc[o,1]; sizes=q.compute_cell_sizes()["Area"][o]/(0.01*s); yb=cy[0]-sizes[0]/2; yt=cy[-1]+sizes[-1]/2
H=yt-yb; flank=1.8*H; Lx=10*H; th=0.01*s
dxc=H/48; nx=int(Lx/dxc); ne=96; nf=60
y0,y1,y2,y3=yb-flank,yb,yt,yt+flank
V=[(0,y0),(Lx,y0),(Lx,y1),(0,y1),(Lx,y2),(0,y2),(Lx,y3),(0,y3)]
verts=[]
for (x,y) in [(0,y0),(Lx,y0),(Lx,y1),(0,y1),(0,y2),(Lx,y2),(Lx,y3),(0,y3)]: verts.append((x,y,0))
for (x,y) in [(0,y0),(Lx,y0),(Lx,y1),(0,y1),(0,y2),(Lx,y2),(Lx,y3),(0,y3)]: verts.append((x,y,th))
vs="\n".join(f"({x} {y} {z})" for x,y,z in verts)
bm=f"""FoamFile{{version 2.0;format ascii;class dictionary;object blockMeshDict;}}
convertToMeters 1;
vertices ( {vs} );
blocks (
 hex (0 1 2 3 8 9 10 11) ({nx} {nf} 1) simpleGrading (1 0.2 1)
 hex (3 2 5 4 11 10 13 12) ({nx} {ne} 1) simpleGrading (1 1 1)
 hex (4 5 6 7 12 13 14 15) ({nx} {nf} 1) simpleGrading (1 5 1) );
edges ();
boundary (
 inlet {{ type patch; faces ((3 11 12 4)); }}
 coflow {{ type patch; faces ((0 8 11 3) (4 12 15 7)); }}
 bottom {{ type patch; faces ((0 1 9 8)); }}
 top {{ type patch; faces ((7 15 14 6)); }}
 outlet {{ type patch; faces ((1 2 10 9) (2 5 13 10) (5 6 14 13)); }}
 frontAndBack {{ type empty; faces ((0 3 2 1) (3 4 5 2) (4 7 6 5) (8 9 10 11) (11 10 13 12) (12 13 14 15)); }} );
"""
open(f"{case}/system/blockMeshDict","w").write(bm)
yf=yb+(np.arange(ne)+0.5)*H/ne
def interp(a): return np.interp(yf,cy,a[o])
Ud=d["U"]; fld={"U":np.column_stack([interp(Ud[:,0]),interp(Ud[:,1]),np.zeros(ne)]),"T":interp(d["T"]),"p":interp(d["p"])}

hdr=lambda c,o_:f"FoamFile{{version 2.0;format ascii;class {c};object {o_};}}\n"
open(f"{case}/constant/boundaryData/inlet/points","w").write(f"{ne}\n(\n"+"\n".join(f"(0 {y} {th/2})" for y in yf)+"\n)\n")
for k,v in fld.items():
    if v.ndim==2: body="\n".join(f"({a} {b} {c})" for a,b,c in v); cl="vectorField"
    else: body="\n".join(str(a) for a in v); cl="scalarField"
    open(f"{case}/constant/boundaryData/inlet/0/{k}","w").write(f"{ne}\n(\n{body}\n)\n")

FF=lambda c,o_:f"FoamFile{{version 2.0;format ascii;class {c};object {o_};}}\n"
def mapped(k): return f"type timeVaryingMappedFixedValue; fieldTableName {k}; setAverage off; offset {'(0 0 0)' if k=='U' else 0}; mapMethod nearest;"
def ff(cls,obj,dim,intern,bd): return FF(cls,obj)+f"dimensions {dim};\ninternalField uniform {intern};\nboundaryField\n{{\n"+bd+"\n}\n"
def bdy(inlet,base,far,out): return f" inlet {{ {inlet} }}\n coflow {{ {base} }}\n bottom {{ {far} }}\n top {{ {far} }}\n outlet {{ {out} }}\n frontAndBack {{ type empty; }}"
pa=pinf
wt=f"type waveTransmissive; field p; psi thermo:psi; gamma 1.4; fieldInf {pa}; lInf {Lx}; value uniform {pa};"
open(f"{case}/0/p","w").write(ff("volScalarField","p","[1 -1 -2 0 0 0 0]",pa,bdy(mapped("p"),"type zeroGradient;",wt,wt)))
open(f"{case}/0/T","w").write(ff("volScalarField","T","[0 0 0 1 0 0 0]",Tinf,bdy(mapped("T"),"type zeroGradient;",f"type inletOutlet; inletValue uniform {Tinf}; value uniform {Tinf};",f"type inletOutlet; inletValue uniform {Tinf}; value uniform {Tinf};")))
pio="type pressureInletOutletVelocity; value uniform (0 0 0);"
open(f"{case}/0/U","w").write(ff("volVectorField","U","[0 1 -1 0 0 0 0]","(0 0 0)",bdy(mapped("U"),"type slip;",pio,pio)))
open(f"{case}/constant/thermophysicalProperties","w").write(FF("dictionary","thermophysicalProperties")+"""thermoType { type hePsiThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleInternalEnergy; }
mixture { specie { molWeight 28.96; } thermodynamics { Cp 1005; Hf 0; } transport { mu 0; Pr 1; } }
""")
open(f"{case}/constant/turbulenceProperties","w").write(FF("dictionary","turbulenceProperties")+"simulationType laminar;\n")
open(f"{case}/system/fvSchemes","w").write(FF("dictionary","fvSchemes")+"""fluxScheme Kurganov;
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(tauMC) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; reconstruct(rho) vanLeer; reconstruct(U) vanLeerV; reconstruct(T) vanLeer; }
snGradSchemes { default corrected; }
""")
open(f"{case}/system/fvSolution","w").write(FF("dictionary","fvSolution")+"""solvers { "(rho|rhoU|rhoE)" { solver diagonal; } U { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-09; relTol 0; } "(e|h)" { $U; tolerance 1e-10; relTol 0; } }
""")
open(f"{case}/system/controlDict","w").write(FF("dictionary","controlDict")+f"""application rhoCentralFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {endT};
deltaT 1e-9; writeControl adjustableRunTime; writeInterval {endT};
purgeWrite 0; writeFormat ascii; writePrecision 8; timeFormat general; timePrecision 8;
runTimeModifiable no; adjustTimeStep yes; maxCo 0.3; maxDeltaT 1e-5;
""")
open(f"{case}/system/decomposeParDict","w").write("FoamFile{version 2.0;format ascii;class dictionary;object decomposeParDict;}\nnumberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n ( %s 1 1 ); delta 0.001; }\n"%(NP,NP))
json.dump(dict(yb=yb,yt=yt,Lx=Lx,H=H,nx=nx,s=s),open(case+"/pmeta.json","w"))
print(name,"H",H,"cells",nx*(2*nf+ne))
sh=f"source ${{FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}} > /dev/null 2>&1; set -e; cd {case}; blockMesh>log.block 2>&1; decomposePar>log.decomp 2>&1; mpirun --allow-run-as-root -np {NP} rhoCentralFoam -parallel>log.run 2>&1; reconstructPar -latestTime >log.recon 2>&1;"
subprocess.run(["bash","-c",sh],check=True)
