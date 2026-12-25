import numpy as np,sys,os,shutil,json
from geo_uq import build
side=sys.argv[1]; d=float(sys.argv[2]) if len(sys.argv)>2 else 0.0009; nv=int(sys.argv[3]) if len(sys.argv)>3 else 56
V,m=build(side); case=f"cases/{side}"; names=list(V); idx={k:i for i,k in enumerate(names)}; N=len(names); dz=0.01
cnt=lambda a,b:max(2,int(round(np.hypot(V[a][0]-V[b][0],V[a][1]-V[b][1])/d)))
gl="((0.5 0.5 5)(0.5 0.5 0.2))"; G="1 "+gl+" 1"
B=[(['P0','P1','T1','T0'],cnt('P0','P1'),nv,G),(['P1','P1b','T1b','T1'],2,nv,G),(['P1b','P2','T2','T1b'],cnt('P1b','P2'),nv,G),
   (['P2','P3','T3','T2'],cnt('P2','P3'),nv,G),(['P3','P4','T4','T3'],cnt('P3','P4'),nv,G)]
face=lambda p,q:"(%d %d %d %d)"%(idx[p],idx[q],idx[q]+N,idx[p]+N)
patches={'inlet':[('T0','P0')],'outlet':[('P4','T4')],'fuel':[('P1','P1b')],
 'floor':[('P0','P1'),('P1b','P2'),('P2','P3'),('P3','P4')],'roof':[('T0','T1'),('T1','T1b'),('T1b','T2'),('T2','T3'),('T3','T4')]}
shutil.rmtree(case,ignore_errors=True)
for dd in("0","constant","system"): os.makedirs(f"{case}/{dd}")
S="\n".join("  (%.8f %.8f 0)"%V[k] for k in names)+"\n"+"\n".join("  (%.8f %.8f %g)"%(V[k][0],V[k][1],dz) for k in names)
bl="\n".join("  hex (%s) (%d %d 1) simpleGrading (%s)"%(" ".join(str(idx[q]) for q in qd)+" "+" ".join(str(idx[q]+N) for q in qd),n1,n2,gr) for qd,n1,n2,gr in B)
pt=""
for pn,ed in patches.items():
    t="wall" if pn in("floor","roof") else "patch"
    pt+=f"  {pn}\n  {{\n    type {t};\n    faces\n    (\n"+"\n".join("      "+face(a,b_) for a,b_ in ed)+"\n    );\n  }\n"
pt+="  frontAndBack\n  {\n    type empty;\n    faces\n    (\n"+"\n".join("      (%d %d %d %d)"%tuple(idx[q] for q in qd[::-1]) for qd,_,_,_ in B)+"\n"+"\n".join("      (%d %d %d %d)"%tuple(idx[q]+N for q in qd) for qd,_,_,_ in B)+"\n    );\n  }\n"
open(f"{case}/system/blockMeshDict","w").write("FoamFile\n{ version 2.0; format ascii; class dictionary; object blockMeshDict; }\n"+f"convertToMeters 1;\nvertices\n(\n{S}\n);\nblocks\n(\n{bl}\n);\nedges ();\nboundary\n(\n{pt});\nmergePatchPairs ();\n")
print(side,"cells",sum(n1*n2 for _,n1,n2,_ in B))
