import sys,os,shutil,subprocess,numpy as np
from geo_uq import build
from inflow import engine
side=sys.argv[1]; Mf=float(sys.argv[2]); phi=0.8
name=f"{side}_M{Mf:g}"; case=f"runs/{name}"; shutil.rmtree(case,ignore_errors=True)
subprocess.run(f"python3 mesh_uq.py {side} 0.0012 40 >/dev/null",shell=True,check=True)
for d in("0","constant/polyMesh","system"): os.makedirs(f"{case}/{d}",exist_ok=True)
shutil.copy(f"cases/{side}/system/blockMeshDict",f"{case}/system/")
E=engine(Mf); V,m=build(side); th=m['th']; hin=m['hin']
R=287.0; U=E['U2']; p=E['p2']; T=E['T2']
YO2=0.233; fs=YO2*4.032/31.998; mair=E['rho2']*U*hin; mf=phi*fs*mair
Tj=250.0; Rh=8314.46/2.016; Uj=np.sqrt(1.405*Rh*Tj); L=np.hypot(0.001,0.001*np.tan(th))
pj=mf/(Uj*np.sin(np.pi/4)*L)*Rh*Tj
t=np.array([np.cos(th),np.sin(th)]); n=np.array([-np.sin(th),np.cos(th)]); dj=(t+n)/np.sqrt(2); Uv=Uj*dj
I=0.01; k=1.5*(I*U)**2; om=np.sqrt(k)/(0.5477*0.001)
sp="H2 H O O2 OH H2O HO2 H2O2 AR N2".split()
hdr=lambda c,o:f"FoamFile{{version 2.0;format ascii;class {c};object {o};}}\n"
def field(o,dims,cls,internal,bc):
    s=hdr(cls,o)+f"dimensions {dims};\ninternalField uniform {internal};\nboundaryField\n{{\n"
    for pn,b in bc.items(): s+=f" {pn} {{ {b} }}\n"
    open(f"{case}/0/{o}","w").write(s+" frontAndBack { type empty; }\n}\n")
def bcs(inl,out,wall,fuel): return dict(inlet=inl,outlet=out,floor=wall,roof=wall,fuel=fuel)
fv=lambda v:f"type fixedValue; value uniform {v};"; zg="type zeroGradient;"
field("p","[1 -1 -2 0 0 0 0]","volScalarField",p,bcs(fv(p),zg,zg,fv(pj)))
field("T","[0 0 0 1 0 0 0]","volScalarField",T,bcs(fv(T),zg,fv(300),fv(Tj)))
Uf=lambda v:f"({v[0]:.6g} {v[1]:.6g} 0)"
field("U","[0 1 -1 0 0 0 0]","volVectorField",Uf((U,0)),bcs(fv(Uf((U,0))),zg,"type noSlip;",fv(Uf(Uv))))
field("k","[0 2 -2 0 0 0 0]","volScalarField",k,bcs(fv(k),zg,f"type kqRWallFunction; value uniform {k};",fv(k)))
field("omega","[0 0 -1 0 0 0 0]","volScalarField",om,bcs(fv(om),zg,f"type omegaWallFunction; value uniform {om};",fv(om)))
field("nut","[0 2 -1 0 0 0 0]","volScalarField",0,bcs("type calculated; value uniform 0;","type calculated; value uniform 0;","type nutkWallFunction; value uniform 0;","type calculated; value uniform 0;"))
field("alphat","[1 -1 -1 0 0 0 0]","volScalarField",0,bcs("type calculated; value uniform 0;","type calculated; value uniform 0;","type compressible::alphatWallFunction; Prt 0.85; value uniform 0;","type calculated; value uniform 0;"))
for s in sp:
    a={"O2":YO2,"N2":1-YO2}.get(s,0.0); f=1.0 if s=="H2" else 0.0
    field(s,"[0 0 0 0 0 0 0]","volScalarField",a,bcs(fv(a),zg,zg,fv(f)))
for f_ in("reactions",):shutil.copy("chem/reactions",f"{case}/constant/reactions")
shutil.copy("chem/thermo.mech",f"{case}/constant/thermo")
w=lambda p_,t_:open(f"{case}/{p_}","w").write(t_)
w("constant/thermophysicalProperties",hdr("dictionary","thermophysicalProperties")+"thermoType { type heRhoThermo; mixture reactingMixture; transport sutherland; thermo janaf; energy sensibleEnthalpy; equationOfState perfectGas; specie specie; }\ninertSpecie N2;\nchemistryReader foamChemistryReader;\nfoamChemistryFile \"$FOAM_CASE/constant/reactions\";\nfoamChemistryThermoFile \"$FOAM_CASE/constant/thermo\";\n")
w("constant/combustionProperties",hdr("dictionary","combustionProperties")+"combustionModel PaSR;\nPaSRCoeffs { Cmix 1.0; turbulentReaction yes; }\n")
w("constant/chemistryProperties",hdr("dictionary","chemistryProperties")+"chemistryType { solver ode; }\nchemistry on;\ninitialChemicalTimeStep 1e-9;\nodeCoeffs { solver seulex; absTol 1e-12; relTol 1e-2; }\n")
w("constant/turbulenceProperties",hdr("dictionary","turbulenceProperties")+"simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }\n")
w("constant/g",hdr("uniformDimensionedVectorField","g")+"dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n")
src="templates/"
for f in("fvSchemes","fvSolution"): shutil.copy(src+f,f"{case}/system/{f}")
sol=open(f"{case}/system/fvSolution").read().replace("U|h|k|omega|Yi|O2|N2|H2|H2O","U|h|k|omega|Yi|"+"|".join(sp)); open(f"{case}/system/fvSolution","w").write(sol)
w("system/controlDict",hdr("dictionary","controlDict")+"application rhoReactingFoam;\nstartFrom latestTime; startTime 0; stopAt endTime; endTime 1e-3;\ndeltaT 1e-9; writeControl adjustableRunTime; writeInterval 2e-4;\npurgeWrite 0; writeFormat ascii; writePrecision 8; timeFormat general; timePrecision 8;\nrunTimeModifiable no; adjustTimeStep yes; maxCo 1.0; maxDeltaT 2e-6;\n")
w("system/decomposeParDict",hdr("dictionary","decomposeParDict")+"numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n")
print(name,"Minf",Mf,"engine M %.2f p %.0f T %.0f U %.0f"%(E['M2'],p,T,U),"| mair %.3f kg/s/m  mfuel %.4f  p_jet %.0f Pa  jet U %.0f"%(mair,mf,pj,Uj))
open(f"{case}/meta.json","w").write(__import__("json").dumps(dict(side=side,Minf=Mf,M2=E['M2'],p2=p,T2=T,U2=U,mair=mair,mf=mf,pj=pj,hin=hin)))
