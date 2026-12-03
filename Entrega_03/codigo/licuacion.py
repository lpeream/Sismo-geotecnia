import numpy as np, json
from zeevaert import *
gw=9.81; Pa=101.3
def esfuerzos(z):
    z=np.asarray(z,float)
    s=np.where(z<=15,18.6*z,18.6*15+18.7*(z-15)); u=gw*z
    return s,s-u
def msf(Mw): return 10**2.24/Mw**2.56          # Idriss (Youd et al., 2001)
def rd(z): return np.where(z<=9.15,1-0.00765*z,np.where(z<=23,1.174-0.0267*z,0.744-0.008*z))
def crr_vs(vs1,fc=10.0):
    vc=220-(fc-5)*(10/15) if fc<20 else 210-(fc-20)*(10/15)
    a,b=0.022,2.8
    c=np.where(vs1<vc, a*(vs1/100)**2+b*(1/(vc-vs1)-1/vc), np.inf)
    return c, vc
def correr(n,Aa=0.25,Fa=1.3,Mw=6.9,fc=10.0):
    Tn,T=resolver(n,Aa,Fa); dl,tau=perfil(T,Aa,Fa)
    z=np.arange(0,16,1.0)[1:-0]  # 1..15 m (arena)
    z=np.arange(1,16,1.0)
    tz=np.abs(tau[1:16])
    _,sv=esfuerzos(z)
    csr=0.65*tz/sv
    vs1=150*(Pa/sv)**0.25
    crr,vc=crr_vs(vs1,fc)
    fs=crr/(csr/msf(Mw))
    return z,sv,tz,csr,vs1,crr,fs,vc,T
if __name__=="__main__":
    for n in (1,2):
        for Aa,lab in ((0.25,"Aa=0.25"),(0.196,"Aa=0.196")):
            Fa=1.3 if Aa==0.25 else 1.41
            z,sv,tz,csr,vs1,crr,fs,vc,T=correr(n,Aa,Fa)
            print(f"n={n} {lab} T={T:.3f}  Vs1c={vc:.0f}  MSF={msf(6.9):.3f}")
            print("  z   sv'   tau   CSR   Vs1   CRR   FS")
            for i in range(len(z)):
                print(f"{z[i]:4.0f} {sv[i]:6.1f} {tz[i]:6.1f} {csr[i]:.3f} {vs1[i]:6.1f} {crr[i]:6.3f} {fs[i]:6.2f}")
