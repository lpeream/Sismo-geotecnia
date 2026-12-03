import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
Aa=Av=0.25; Fa=1.3; Fv=1.9; I=1.0
T0=0.1*Av*Fv/(Aa*Fa); Tc=0.48*Av*Fv/(Aa*Fa); Tl=2.4*Fv
def sa(T,Aa=Aa,Av=Av,Fa=Fa,Fv=Fv,I=1.0):
    T=np.asarray(T,float); t0=0.1*Av*Fv/(Aa*Fa); tc=0.48*Av*Fv/(Aa*Fa); tl=2.4*Fv
    return np.where(T<t0,2.5*Aa*Fa*I*(0.4+0.6*T/t0),
           np.where(T<=tc,2.5*Aa*Fa*I,
           np.where(T<=tl,1.2*Av*Fv*I/np.maximum(T,1e-9),1.2*Av*Fv*tl*I/np.maximum(T,1e-9)**2)))
# espectro en roca de la Entrega 2 (PGA 0.196, meseta 0.481, T0=0.10, TC=0.28)
def sa_e2(T,pga=0.196,smax=0.481,t0=0.10,tc=0.28):
    T=np.asarray(T,float)
    return np.where(T<t0,pga+(smax-pga)*T/t0,np.where(T<=tc,smax,smax*tc/np.maximum(T,1e-9)))
# NSR-10 en roca (Entrega 1, perfil B: Fa=Fv=1)
def sa_b(T): return sa(T,Fa=1.0,Fv=1.0)
if __name__=="__main__":
    print(f"T0={T0:.3f} Tc={Tc:.3f} Tl={Tl:.2f}  plateau={2.5*Aa*Fa:.4f}  Sa(0)={sa(0):.4f}  Sa(1s)={float(sa(1.0)):.3f}")
    Tp=np.linspace(0.0,4,801)
    fig,ax=plt.subplots(figsize=(7.2,4.6))
    ax.plot(Tp,sa(Tp),"k",lw=2,label="NSR-10, perfil D (superficie)")
    ax.plot(Tp,sa_b(Tp),color="gray",lw=1.4,ls="--",label="NSR-10, roca (perfil B)")
    ax.plot(Tp,sa_e2(Tp),color="tab:blue",lw=1.6,label="Roca, Entrega 2 (475 años)")
    for T,lab in ((0.465,"$T_1$=0.465 s"),(0.175,"$T_2$=0.175 s")):
        ax.axvline(T,color="tab:red",lw=.8,ls=":"); ax.text(T+0.03,0.93,lab,color="tab:red",fontsize=8,rotation=90,va="top")
    ax.set_xlim(0,4); ax.set_ylim(0,0.95); ax.set_xlabel("Periodo T (s)"); ax.set_ylabel("Aceleración espectral $S_a$ (g)")
    ax.grid(alpha=.3); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig("out/espectro_nsr10_neiva.png",dpi=200)
    Tt=[0,0.05,T0,0.3,0.5,Tc,1.0,1.5,2.0,3.0,Tl,5.0]
    with open("out/espectro_nsr10_neiva.csv","w") as f:
        f.write("T_s,Sa_NSR10_perfilD_g,Sa_NSR10_roca_g,Sa_roca_E2_g\n")
        for T in sorted(set(round(t,3) for t in Tt)):
            f.write(f"{T},{float(sa(T)):.4f},{float(sa_b(T)):.4f},{float(sa_e2(T)):.4f}\n")
    print(open("out/espectro_nsr10_neiva.csv").read())
