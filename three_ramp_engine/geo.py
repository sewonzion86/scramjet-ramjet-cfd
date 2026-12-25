import numpy as np
from scipy.optimize import fsolve
g=1.4
def beta(M,th):
    th=np.radians(th)
    f=lambda b:np.tan(th)-2/np.tan(b)*(M**2*np.sin(b)**2-1)/(M**2*(g+np.cos(2*b))+2)
    b0=np.arcsin(1/M)+1e-4
    bs=np.linspace(b0,np.pi/2-1e-3,4000); v=[f(b) for b in bs]
    for i in range(len(bs)-1):
        if v[i]*v[i+1]<0: return np.degrees(fsolve(f,bs[i])[0])
def after(M,b,th):
    b=np.radians(b);t=np.radians(th)
    Mn=M*np.sin(b)
    Mn2=np.sqrt((1+.2*Mn**2)/(1.4*Mn**2-.2))
    p=1+2*g/(g+1)*(Mn**2-1)
    pr=((g+1)*Mn**2/((g-1)*Mn**2+2))**(g/(g-1))*((g+1)/(2*g*Mn**2-(g-1)))**(1/(g-1))
    return Mn2/np.sin(b-t),p,pr
def chain(ths,M=5.0):
    out=[];p=1;p0=1;cum=0;pr_tot=1
    for th in ths:
        b=beta(M,th); M2,pp,pr=after(M,b,th)
        out.append((cum,b,M,th)); cum+=th; M=M2;p*=pp;pr_tot*=pr
    return out,M,p,pr_tot
def solve(ths,hc,xl_guess=0.79):
    ch,Mi,pi,p0r=chain(ths)
    th=np.radians(np.cumsum(ths)); 
    ang=[np.radians(c+b) for (c,b,_,_) in ch]
    def eqs(v):
        x1,x2,xl,yl=v
        y1=x1*np.tan(th[0]); y2=y1+(x2-x1)*np.tan(th[1])
        ys=y2+(xl-x2)*np.tan(th[2])
        return [yl-xl*np.tan(ang[0]), yl-y1-(xl-x1)*np.tan(ang[1]), yl-y2-(xl-x2)*np.tan(ang[2]), (yl-ys)*np.cos(th[2])-hc]
    s=fsolve(eqs,[0.2,0.5,xl_guess,0.3])
    return s,Mi,pi,p0r
if __name__=="__main__":
    for ths in ([7.6,7,9.4],[8,8,8]):
        s,Mi,pi,p0=solve(ths,0.058)
        print(ths,"x1,x2,xl,yl=",np.round(s,4),"Mi=%.3f p/pinf=%.2f p0r=%.3f"%(Mi,pi,p0))
