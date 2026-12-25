import numpy as np, os, sys, json, shutil, subprocess
from geo import solve
sys.path.insert(0,'../strut_engine')
from gen import vf,HEAD,thermo_text
from scipy.optimize import brentq
def P(v): return np.array(v,float)
def mk(name,ths,zeta,endT,hc=0.058,h=0.05,Liso=0.708,alpha=4.0,Hc=1.4,X0=0.1):
    s,Mi,pi,p0r=solve(ths,hc)
    x1,x2,xl,yl=s
    cum=np.radians(np.cumsum(ths)); th3=cum[2]
    n=lambda t:np.array([-np.sin(t),np.cos(t)]); ax=np.array([np.cos(th3),np.sin(th3)]); nn=n(th3)
    R0=P([0,0]); R1=P([x1,x1*np.tan(cum[0])]); R2=R1+P([x2-x1,(x2-x1)*np.tan(cum[1])])
    L0=P([xl,yl]); Rl=L0-hc*nn
    V={}
    V['A0']=P([-X0,0]);V['R0']=R0;V['R1']=R1;V['R2']=R2;V['Rl']=Rl
    U0=R0+hc*n(cum[0])
    def miter(R,ta,tb):
        nb=n(ta)+n(tb); nb/=np.linalg.norm(nb); return R+hc/np.cos((tb-ta)/2)*nb
    U1=miter(R1,cum[0],cum[1]);U2=miter(R2,cum[1],cum[2])
    V['U0']=U0;V['U1']=U1;V['U2']=U2;V['L0']=L0
    V['B0']=P([-X0,U0[1]]);V['T0']=P([-X0,Hc])
    for i,U in enumerate([U0,U1,U2,L0]): V['W%d'%i]=P([U[0],Hc])
    lc=(hc-h)/np.sin(np.radians(alpha))
    V['Rm']=Rl+lc*ax; V['L1']=L0+lc*P([np.cos(th3-np.radians(alpha)),np.sin(th3-np.radians(alpha))])
    R4=Rl+Liso*ax; C4=R4+h*nn; V['R4']=R4;V['C4']=C4
    dl=np.radians(3.0); gam=np.radians(14.0); dn=np.radians(4.0)
    ax_c=np.array([np.cos(th3+dl),np.sin(th3+dl)])
    sf0,sf1,sc0,sc1,Lc,Ln=0.08,0.081,0.22,0.221,0.45,0.40
    V['Rf0']=R4+sf0*ax; V['Rf1']=R4+sf1*ax; V['Rs0']=R4+sc0*ax; V['Rs1']=R4+sc1*ax; V['Rc']=R4+Lc*ax
    V['Cf0']=C4+sf0*ax_c; V['Cf1']=C4+sf1*ax_c; V['Cs0']=C4+sc0*ax_c; V['Cs1']=C4+sc1*ax_c; V['Cc']=C4+Lc*ax_c
    V['Rn']=V['Rc']+Ln*np.array([np.cos(th3-gam),np.sin(th3-gam)])
    V['Cn']=V['Cc']+Ln*np.array([np.cos(th3+dl+dn),np.sin(th3+dl+dn)])
    V['E']=V['Cn']+0.07*nn; V['TR']=P([V['E'][0]+0.06,Hc])
    names=list(V); idx={k:i for i,k in enumerate(names)}
    dz=0.01
    L=lambda a,b:np.linalg.norm(V[a]-V[b])
    d=0.009; cnt=lambda a,b:max(4,int(round(L(a,b)/d)))
    nh=28; nup=90
    Hup=Hc-L0[1]
    r=brentq(lambda r:1.5e-3*(r**nup-1)/(r-1)-Hup,1.0001,1.2); eup=r**(nup-1)
    gl="((0.5 0.5 3)(0.5 0.5 0.3333))"
    blocks=[]
    def B(q,n1,n2,gr="1"): blocks.append((q,n1,n2,gr))
    B(["A0","R0","U0","B0"],20,nh,"1 "+gl+" 1")
    B(['B0','U0','W0','T0'],20,nup,"1 %g 1"%eup)
    for i,(a,b) in enumerate([('R0','R1'),('R1','R2'),('R2','Rl')],1):
        ua,ub='U%d'%(i-1),('U%d'%i if i<3 else 'L0')
        n1=cnt(a,b); B([a,b,ub,ua],n1,nh,"1 "+gl+" 1")
        B([ua,ub,'W%d'%i,'W%d'%(i-1)],n1,nup,"1 %g 1"%eup)
    B(['L0','E','TR','W3'],200,nup,"1 %g 1"%eup)
    B(['Rl','Rm','L1','L0'],24,nh,"1 "+gl+" 1")
    B(['Rm','R4','C4','L1'],118,nh,"1 "+gl+" 1")
    B(['R4','Rf0','Cf0','C4'],16,nh,"1 "+gl+" 1")
    B(['Rf0','Rf1','Cf1','Cf0'],2,nh,"1 "+gl+" 1")
    B(['Rf1','Rs0','Cs0','Cf1'],28,nh,"1 "+gl+" 1")
    B(['Rs0','Rs1','Cs1','Cs0'],2,nh,"1 "+gl+" 1")
    B(['Rs1','Rc','Cc','Cs1'],46,nh,"1 "+gl+" 1")
    B(['Rc','Rn','Cn','Cc'],67,nh,"1 "+gl+" 1")
    face=lambda p,q:"(%d %d %d %d)"%(idx[p],idx[q],idx[q]+len(names),idx[p]+len(names))
    patches={'inlet':[('B0','A0'),('T0','B0')],'top':[('W0','T0'),('W1','W0'),('W2','W1'),('W3','W2'),('TR','W3')],
     'outTop':[('E','TR')],'outlet':[('Rn','Cn')],'slipBottom':[('A0','R0')],
     'ramp':[('R0','R1'),('R1','R2'),('R2','Rl')],
     'floor':[('Rl','Rm'),('Rm','R4'),('R4','Rf0'),('Rf1','Rs0'),('Rs0','Rs1'),('Rs1','Rc'),('Rc','Rn')],'fuel':[('Rf0','Rf1')],'fuelC':[('Cs1','Cs0')],
     'cowlIn':[('L1','L0'),('C4','L1'),('Cf0','C4'),('Cf1','Cf0'),('Cs0','Cf1'),('Cc','Cs1'),('Cn','Cc')],'cowlOut':[('L0','E')]}
    case=f"runs/{name}"; shutil.rmtree(case,ignore_errors=True)
    for dd in("0","constant","system"): os.makedirs(f"{case}/{dd}")
    S="\n".join("  (%.8f %.8f 0)"%tuple(V[k]) for k in names)+"\n"+"\n".join("  (%.8f %.8f %g)"%(V[k][0],V[k][1],dz) for k in names)
    bl="\n".join("  hex (%s) (%d %d 1) simpleGrading (%s)"%(" ".join(str(idx[q]) for q in qd)+" "+" ".join(str(idx[q]+len(names)) for q in qd),n1,n2,gr) for qd,n1,n2,gr in blocks)
    pt=""
    for pn,ed in patches.items():
        t={"slipBottom":"symmetryPlane","ramp":"wall","floor":"wall","cowlIn":"wall","cowlOut":"wall"}.get(pn,"patch")
        pt+=f"  {pn}\n  {{\n    type {t};\n    faces\n    (\n"+"\n".join("      "+face(a,b_) for a,b_ in ed)+"\n    );\n  }\n"
    FF=lambda c,o:f"FoamFile\n{{ version 2.0; format ascii; class {c}; object {o}; }}\n"
    open(f"{case}/system/blockMeshDict","w").write(FF("dictionary","blockMeshDict")+f"convertToMeters 1;\nvertices\n(\n{S}\n);\nblocks\n(\n{bl}\n);\nedges ();\nboundary\n(\n{pt});\nmergePatchPairs ();\n")
    pinf,Tinf,Uinf=560.,236.9,1542.8
    k0=1.5*(0.001*Uinf)**2*100; w0=np.sqrt(k0)/(0.5477*0.01)
    zg="type zeroGradient;"; fxv=lambda v:f"type fixedValue;\nvalue uniform {v};"
    def bcs(inl,top,outt,out,wall,fuel,fuelC=None):
        return {"fuelC":(fuelC if fuelC is not None else fuel),"inlet":inl,"top":top,"outTop":outt,"outlet":out,"ramp":wall,"floor":wall,"cowlIn":wall,"cowlOut":wall,"fuel":fuel,"slipBottom":"type symmetryPlane;","frontAndBack":"type empty;"}
    farp=f"type freestreamPressure;\nfreestreamValue uniform {pinf};\nsupersonic true;\nvalue uniform {pinf};"
    inT=lambda v:f"type inletOutlet;\ninletValue uniform {v};\nvalue uniform {v};"
    Uv=f"({Uinf} 0 0)"; Uf=1203.0; uf=Uf*(np.cos(np.pi/4)*ax+np.sin(np.pi/4)*nn)
    UF=f"({uf[0]:.4f} {uf[1]:.4f} 0)"
    thc=th3+np.radians(3.0); axc=np.array([np.cos(thc),np.sin(thc)]); ncw=np.array([-np.sin(thc),np.cos(thc)])
    ufc=Uf*(np.cos(np.pi/4)*axc-np.sin(np.pi/4)*ncw); UFC=f"({ufc[0]:.4f} {ufc[1]:.4f} 0)"
    F={}
    F["p"]=vf("p","[1 -1 -2 0 0 0 0]",pinf,bcs(farp,farp,farp,zg,zg,fxv(20000.0),fxv(20000.0)))
    F["T"]=vf("T","[0 0 0 1 0 0 0]",Tinf,bcs(inT(Tinf),inT(Tinf),inT(Tinf),zg,zg,fxv(250.0),fxv(250.0)))
    fs=lambda v:f"type freestreamVelocity;\nfreestreamValue uniform {v};\nvalue uniform {v};"
    F["U"]=vf("U","[0 1 -1 0 0 0 0]",Uv,bcs(fs(Uv),fs(Uv),fs(Uv),zg,"type noSlip;",fxv(UF),fxv(UFC)),"volVectorField")
    F["k"]=vf("k","[0 2 -2 0 0 0 0]",k0,bcs(inT(k0),inT(k0),inT(k0),zg,f"type kqRWallFunction;\nvalue uniform {k0};",fxv(k0*2),fxv(k0*2)))
    F["omega"]=vf("omega","[0 0 -1 0 0 0 0]",w0,bcs(inT(w0),inT(w0),inT(w0),zg,f"type omegaWallFunction;\nvalue uniform {w0};",fxv(w0*2),fxv(w0*2)))
    c0="type calculated;\nvalue uniform 0;"
    F["nut"]=vf("nut","[0 2 -1 0 0 0 0]",0,bcs(c0,c0,c0,c0,"type nutkWallFunction;\nvalue uniform 0;",c0,c0))
    F["alphat"]=vf("alphat","[1 -1 -1 0 0 0 0]",0,bcs(c0,c0,c0,c0,"type compressible::alphatWallFunction;\nPrt 0.85;\nvalue uniform 0;",c0,c0))
    yin={"H2":0.0,"O2":0.233,"H2O":0.0,"N2":0.767}
    for sp in yin:
        yf=1.0 if sp=="H2" else 0.0
        F[sp]=vf(sp,"[0 0 0 0 0 0 0]",yin[sp],bcs(inT(yin[sp]),inT(yin[sp]),inT(yin[sp]),zg,zg,fxv(yf),fxv(yf)))
    for n_,t_ in F.items(): open(f"{case}/0/{n_}","w").write(t_)
    open(f"{case}/constant/thermo","w").write(thermo_text())
    A,Ta=4.53e9,10360.0
    open(f"{case}/constant/reactions","w").write(HEAD("dictionary","reactions")+"elements 3 ( O H N );\nspecies 4 ( H2 O2 H2O N2 );\nreactions\n{\n r0\n {\n  type irreversibleArrheniusReaction;\n  reaction \"2H2^1 + O2^1 = 2H2O\";\n  A %.6e;\n  beta 0;\n  Ta %.1f;\n }\n}\n"%(A,Ta))
    open(f"{case}/constant/thermophysicalProperties","w").write(HEAD("dictionary","thermophysicalProperties")+"""
thermoType { type heRhoThermo; mixture reactingMixture; transport sutherland; thermo janaf; energy sensibleEnthalpy; equationOfState perfectGas; specie specie; }
inertSpecie N2;
chemistryReader foamChemistryReader;
foamChemistryFile "$FOAM_CASE/constant/reactions";
foamChemistryThermoFile "$FOAM_CASE/constant/thermo";
""")
    open(f"{case}/constant/chemistryProperties","w").write(HEAD("dictionary","chemistryProperties")+"""
chemistryType { solver ode; }
chemistry on;
initialChemicalTimeStep 1e-8;
odeCoeffs { solver seulex; absTol 1e-12; relTol 1e-2; }
""")
    open(f"{case}/constant/combustionProperties","w").write(HEAD("dictionary","combustionProperties")+"combustionModel PaSR;\nPaSRCoeffs { Cmix 1.0; turbulentReaction yes; }\n")
    open(f"{case}/constant/turbulenceProperties","w").write(HEAD("dictionary","turbulenceProperties")+"simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }\n")
    open(f"{case}/constant/g","w").write(HEAD("uniformDimensionedVectorField","g")+"dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n")
    open(f"{case}/constant/hRef","w").write(HEAD("uniformDimensionedScalarField","hRef")+"dimensions [0 2 -2 0 0 0 0];\nvalue 0;\n")
    open(f"{case}/system/controlDict","w").write(HEAD("dictionary","controlDict")+f"""
application rhoReactingFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {endT};
deltaT 1e-8; writeControl adjustableRunTime; writeInterval {endT/4};
purgeWrite 0; writeFormat ascii; writePrecision 8; timeFormat general; timePrecision 8;
runTimeModifiable no; adjustTimeStep yes; maxCo 1.0; maxDeltaT 4e-6;
""")
    open(f"{case}/system/fvSchemes","w").write(HEAD("dictionary","fvSchemes")+"""
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; grad(U) cellLimited Gauss linear 1; }
divSchemes
{
 default none;
 div(phi,U) Gauss upwind;
 div(phi,Yi_h) Gauss upwind;
 div(phi,K) Gauss limitedLinear 1;
 div(phi,k) Gauss upwind;
 div(phi,omega) Gauss upwind;
 div(phiv,p) Gauss upwind;
 div(phid,p) Gauss upwind;
 div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
""")
    open(f"{case}/system/fvSolution","w").write(HEAD("dictionary","fvSolution")+"""
solvers
{
 "rho.*" { solver diagonal; }
 p { solver GAMG; smoother GaussSeidel; tolerance 1e-9; relTol 0.01; }
 pFinal { $p; relTol 0; }
 "(U|h|k|omega|Yi|O2|N2|H2|H2O)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.01; }
 "(U|h|k|omega|Yi|O2|N2|H2|H2O)Final" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; transonic yes; pMin 100; pMax 2e6; }
""")
    open(f"{case}/system/decomposeParDict","w").write("FoamFile{version 2.0;format ascii;class dictionary;object decomposeParDict;}\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n ( 2 1 1 ); delta 0.001; }\n")
    ncell=sum(n1*n2 for _,n1,n2,_ in blocks)
    json.dump(dict(V={k:list(map(float,v)) for k,v in V.items()},ths=ths,zeta=zeta,hc=hc,h=h,yl=float(yl),xl=float(xl),Mi=Mi,pi=pi,p0r=p0r,sf0=sf0,sc0=sc0),open(f"{case}/meta.json","w"))
    print(name,"cells",ncell,"E",V['E'],"TR",V['TR'])
if __name__=="__main__":
    name=sys.argv[1]; mk(name,[7.6,7,9.4],0.0,float(sys.argv[2]))
