import numpy as np
from scipy.optimize import brentq
g=1.4
def beta(M,d):
    d=np.radians(d); f=lambda b: np.tan(d)-2/np.tan(b)*(M*M*np.sin(b)**2-1)/(M*M*(g+np.cos(2*b))+2)
    bmin=np.arcsin(1/M)+1e-6;
    bs=np.linspace(bmin,np.radians(89.9),4000); v=[f(b) for b in bs]
    for i in range(len(bs)-1):
        if v[i]*v[i+1]<0: return brentq(f,bs[i],bs[i+1])
def oblique(M,dd):
    b=beta(M,dd); d=np.radians(dd); Mn1=M*np.sin(b); Mn2=np.sqrt((1+0.2*Mn1**2)/(1.4*Mn1**2-0.2)); M2=Mn2/np.sin(b-d)
    pr=1+2*g/(g+1)*(Mn1**2-1); rr=(g+1)*Mn1**2/((g-1)*Mn1**2+2); return b,M2,pr,rr,pr/rr
def run(M0,deltas):
    M=M0;P=1;R=1;T=1;P0r=1;out=[]
    for dd in deltas:
        b,M2,pr,rr,tr=oblique(M,dd); 
        Mn1=M*np.sin(b); p0r=((g+1)*Mn1**2/((g-1)*Mn1**2+2))**(g/(g-1))*((g+1)/(2*g*Mn1**2-(g-1)))**(1/(g-1))
        P*=pr;R*=rr;T*=tr;P0r*=p0r; out.append((dd,np.degrees(b),M2,P,T,P0r)); M=M2
    return M,P,R,T,P0r,out
if __name__=="__main__":
    for ds in [(7,7,7),(8,8,8),(8,9,10),(9,9,9),(7,8,9,10)]:
        M,P,R,T,P0,o=run(5.0,ds); print(ds,"M=%.2f p=%.1f rho=%.2f T=%.2f p0r=%.3f"%(M,P,R,T,P0))
        CR=1/(R*M*np.sqrt(T)/(5.0)); print("   CR=%.2f  T(K)@221.5=%.0f p(kPa)=%.1f"%(CR,T*221.55,P*2.549), [(round(a,1),round(b,1),round(c,2)) for a,b,c,*_ in o])
