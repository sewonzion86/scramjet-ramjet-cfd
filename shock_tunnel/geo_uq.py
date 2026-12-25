import numpy as np,json,os,shutil,sys
def build(side="HC",d=0.0008):
    th=np.radians({"HC":12.5,"LC":7.0}[side]); Lin,Lc,Ntot=0.1793,0.380,0.7549; Lnz=Ntot-Lin-Lc; Hc=0.026; thn=np.radians(9.0)
    hin=Hc+Lin*np.tan(th); xi=0.130
    V={}
    V['P0']=(0,0); V['P1']=(xi/np.cos(th)*np.cos(th),xi*np.tan(th)); V['P1b']=(xi+0.001,(xi+0.001)*np.tan(th))
    V['P2']=(Lin,Lin*np.tan(th)); V['P3']=(Lin+Lc,Lin*np.tan(th)); V['P4']=(Ntot,Lin*np.tan(th)-Lnz*np.tan(thn))
    V['T0']=(0,hin); V['T1']=(xi,hin); V['T1b']=(xi+0.001,hin); V['T2']=(Lin,hin); V['T3']=(Lin+Lc,hin); V['T4']=(Ntot,hin)
    return V,dict(th=th,hin=hin,Lin=Lin,Lc=Lc,Lnz=Lnz,Hc=Hc,xi=xi)
if __name__=="__main__":
    for s in ("HC","LC"):
        V,m=build(s); print(s,{k:round(v,4) if not isinstance(v,tuple) else v for k,v in m.items()}); print(" exit height",V['T4'][1]-V['P4'][1])
