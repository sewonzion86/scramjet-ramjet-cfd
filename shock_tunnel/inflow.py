import numpy as np
def obl(M1,th,g=1.4):
    from scipy.optimize import brentq
    f=lambda b: np.tan(th)-2/np.tan(b)*(M1**2*np.sin(b)**2-1)/(M1**2*(g+np.cos(2*b))+2)
    b=brentq(f,np.arcsin(1/M1)+1e-4,np.radians(40))
    Mn=M1*np.sin(b); p=1+2*g/(g+1)*(Mn**2-1); r=(g+1)*Mn**2/((g-1)*Mn**2+2)
    Mn2=np.sqrt((1+(g-1)/2*Mn**2)/(g*Mn**2-(g-1)/2)); return b,Mn2/np.sin(b-th),p,p/r
def engine(Minf,Tinf=212.0,q=52300.0,th=np.radians(9.2),g=1.4,R=287.0):
    pinf=q/(0.5*g*Minf**2); b,M2,pr,tr=obl(Minf,th)
    p2,T2=pinf*pr,Tinf*tr; U2=M2*np.sqrt(g*R*T2); return dict(Minf=Minf,pinf=pinf,beta=np.degrees(b),M2=M2,p2=p2,T2=T2,U2=U2,rho2=p2/(R*T2))
if __name__=="__main__":
    for M in (9.89,9.0,8.0): print({k:round(float(v),3) for k,v in engine(M).items()})
