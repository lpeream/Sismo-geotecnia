import numpy as np
g=9.81
# estratos: (espesor m, gamma kN/m3, Vs m/s)
EST=[(15,18.6,150.0),(15,18.7,385.0)]
def subestratos(d=1.0):
    out=[]
    for H,gam,vs in EST:
        rho=gam/g; G=rho*vs**2
        out += [(d,rho,G)]*int(round(H/d))
    return out
def perfil(T,Aa,Fa,d=1.0):
    w=2*np.pi/T; sub=subestratos(d)
    dl=[Aa*Fa*g/w**2]; tau=[0.0]
    for di,rho,G in sub:
        N=rho*di**2*w**2/(4*G); A=(1-N)/(1+N); B=di/G/(1+N); C=0.5*rho*di*w**2
        d1=A*dl[-1]-B*tau[-1]; t1=C*(dl[-1]+d1)+tau[-1]
        dl.append(d1); tau.append(t1)
    return np.array(dl),np.array(tau)
def resolver(n,Aa=0.25,Fa=1.3):
    Tn=4/(2*n-1)*sum(H/v for H,_,v in EST)
    f=lambda T: perfil(T,Aa,Fa)[0][-1]/perfil(T,Aa,Fa)[0][0]
    T0,T1=Tn,0.9*Tn; r0,r1=f(T0),f(T1)
    for _ in range(60):
        T2=T1-r1*(T1-T0)/(r1-r0); T0,r0=T1,r1; T1,r1=T2,f(T2)
        if abs(r1)<1e-12: break
    return Tn,T1
if __name__=="__main__":
    for n in (1,2,3):
        Tn,T=resolver(n); dl,tau=perfil(T,0.25,1.3)
        gam=(dl[:-1]-dl[1:])/1.0*100
        print(f"n={n}: Tn(ec1)={Tn:.4f}  T={T:.4f}  d0={dl[0]*1000:.2f} mm  tau30={tau[-1]:.1f} kPa  taumax={abs(tau).max():.1f} kPa  gammax={abs(gam).max():.3f}%  cambios signo d={int(((dl[:-1]*dl[1:])<0).sum())}")
