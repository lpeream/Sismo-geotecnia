"""Análisis modal de Zeevaert (1980) para el perfil de Neiva (Entrega 3, punto 3).

Ecuaciones (las mismas de la hoja "Zeevaert modal"):
  Tn = 4/(2n-1) * sum(d/Vs)                       periodo inicial
  w = 2*pi/T
  N = rho*d^2*w^2/(4G),  A = (1-N)/(1+N),  B = d/((1+N)G),  C = 0.5*rho*d*w^2
  delta_{i+1} = A*delta_i - B*tau_i
  tau_{i+1}   = C*(delta_i + delta_{i+1}) + tau_i
  En superficie: tau = 0, delta = Aa*g*Fa/w^2.  En la roca: delta = 0.
El periodo de cada modo es el T que anula delta en la roca. Luego se degrada G con
la deformación efectiva (0.65*gamma) y las curvas del punto 2, hasta que T converge.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq

RAIZ = Path(__file__).resolve().parents[1]
FIG = RAIZ / "figuras"
RES = RAIZ / "datos" / "resultados"

G_GRAV = 9.81
AA, FA = 0.25, 1.3          # NSR-10: Neiva Aa = 0.25; perfil D con Aa = 0.25 -> Fa = 1.3
SSR = 0.65                  # deformación efectiva = 0.65 * gamma máxima
N_SUB = 15                  # subcapas de 1 m por estrato

# Estratos (Tabla 6 del informe)
ESTRATOS = [
    dict(nombre="E1 arena", espesor=15.0, vs=150.0, gamma_h=18.6),
    dict(nombre="E2 arcilla", espesor=15.0, vs=385.0, gamma_h=18.7),
]

# Curva E1: ensayos (Tabla 10). Curva E2: Zhang, Holoceno (Tabla 12).
GAM_E1 = np.array([1e-4, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10])
RAT_E1 = np.array([1, .939, .935, .921, .897, .835, .746, .618, .415, .264, .151, .071, .033])
GR_E2, ALFA_E2 = 0.1577, 0.962


def g_gmax(estrato, gamma_pct):
    x = max(gamma_pct, 1e-4)
    if estrato == 0:
        return float(np.interp(np.log10(x), np.log10(GAM_E1), RAT_E1))
    return 1.0 / (1.0 + (x / GR_E2) ** ALFA_E2)


def perfil():
    d, rho, gmax, est = [], [], [], []
    for k, e in enumerate(ESTRATOS):
        for _ in range(N_SUB):
            d.append(e["espesor"] / N_SUB)
            r = e["gamma_h"] * 1000 / G_GRAV
            rho.append(r)
            gmax.append(r * e["vs"] ** 2)
            est.append(k)
    return np.array(d), np.array(rho), np.array(gmax), np.array(est)


D, RHO, GMAX, EST = perfil()
Z = np.r_[0, np.cumsum(D)]


def barrido(T, G):
    w = 2 * np.pi / T
    dmax = AA * G_GRAV * FA / w ** 2
    N = RHO * D ** 2 * w ** 2 / (4 * G)
    A = (1 - N) / (1 + N)
    B = D / ((1 + N) * G)
    C = 0.5 * RHO * D * w ** 2
    de, ta = [dmax], [0.0]
    for i in range(len(D)):
        dn = A[i] * de[-1] - B[i] * ta[-1]
        ta.append(C[i] * (de[-1] + dn) + ta[-1])
        de.append(dn)
    return np.array(de), np.array(ta)


def periodo(n, G):
    """T del modo n: la raíz de delta_base(T) = 0 más cercana al T inicial."""
    t0 = 4 / (2 * n - 1) * np.sum(D / np.sqrt(G / RHO))
    ts = np.linspace(0.3 * t0, 1.7 * t0, 800)
    f = [barrido(t, G)[0][-1] for t in ts]
    raices = [brentq(lambda t: barrido(t, G)[0][-1], ts[i], ts[i + 1])
              for i in range(len(ts) - 1) if np.sign(f[i]) != np.sign(f[i + 1])]
    # el modo n tiene n-1 cruces por cero dentro del perfil
    for r in sorted(raices, key=lambda r: abs(r - t0)):
        de = barrido(r, G)[0][:-1]
        if np.sum(np.sign(de[1:]) != np.sign(de[:-1])) == n - 1:
            return t0, r
    raise RuntimeError(f"No se encontró el modo {n}")


def main():
    RES.mkdir(parents=True, exist_ok=True)
    filas_modos = []
    perfiles = {}
    for n in (1, 2):
        t0, T = periodo(n, GMAX)
        de, ta = barrido(T, GMAX)
        perfiles[n] = (T, de, ta)
        filas_modos.append(dict(modo=n, T_inicial_s=t0, T_s=T, delta_sup_cm=de[0] * 100,
                                delta_base_cm=de[-1] * 100, tau_base_kPa=ta[-1] / 1000))

    # Degradación con el modo 1
    G = GMAX.copy()
    iteraciones = []
    for it in range(15):
        _, T = periodo(1, G)
        de, ta = barrido(T, G)
        gam = np.abs(np.diff(de)) / D * 100
        rat = np.array([g_gmax(EST[i], SSR * gam[i]) for i in range(len(D))])
        iteraciones.append(dict(iteracion=it, T_s=T, delta_sup_cm=de[0] * 100,
                                gamma_max_E1_pct=gam[EST == 0].max(),
                                gamma_max_E2_pct=gam[EST == 1].max(),
                                GGmax_min_E1=(G / GMAX)[EST == 0].min(),
                                GGmax_min_E2=(G / GMAX)[EST == 1].min()))
        if it and abs(iteraciones[-1]["T_s"] - iteraciones[-2]["T_s"]) < 1e-3:
            break
        G = GMAX * rat
    G_fin = G
    T_fin, de_fin, ta_fin = periodo(1, G_fin)[1], *barrido(periodo(1, G_fin)[1], G_fin)
    gam_fin = np.abs(np.diff(de_fin)) / D * 100
    t0_2, T2_fin = periodo(2, G_fin)
    filas_modos.append(dict(modo="1 degradado", T_inicial_s=np.nan, T_s=T_fin,
                            delta_sup_cm=de_fin[0] * 100, delta_base_cm=de_fin[-1] * 100,
                            tau_base_kPa=ta_fin[-1] / 1000))
    de2, ta2 = barrido(T2_fin, G_fin)
    filas_modos.append(dict(modo="2 degradado", T_inicial_s=np.nan, T_s=T2_fin,
                            delta_sup_cm=de2[0] * 100, delta_base_cm=de2[-1] * 100,
                            tau_base_kPa=ta2[-1] / 1000))

    modos = pd.DataFrame(filas_modos)
    its = pd.DataFrame(iteraciones)
    T0, de0, ta0 = perfiles[1]
    gam0 = np.abs(np.diff(de0)) / D * 100
    zc = (Z[:-1] + Z[1:]) / 2
    tabla = pd.DataFrame(dict(z_m=Z, delta_m1_cm=de0 * 100, tau_m1_kPa=ta0 / 1000,
                              delta_m2_cm=perfiles[2][1] * 100, tau_m2_kPa=perfiles[2][2] / 1000,
                              delta_m1_deg_cm=de_fin * 100, tau_m1_deg_kPa=ta_fin / 1000))
    sub = pd.DataFrame(dict(z_centro_m=zc, Gmax_MPa=GMAX / 1e6, gamma_paso0_pct=gam0,
                            G_degradado_MPa=G_fin / 1e6, GGmax=G_fin / GMAX,
                            gamma_degradado_pct=gam_fin))
    modos.to_csv(RES / "zeevaert_modos.csv", index=False)
    its.to_csv(RES / "zeevaert_iteraciones.csv", index=False)
    tabla.to_csv(RES / "zeevaert_perfiles.csv", index=False)
    sub.to_csv(RES / "zeevaert_subcapas.csv", index=False)
    print(modos.round(4).to_string(index=False))
    print(its.round(4).to_string(index=False))

    graficar_modos(perfiles)
    graficar_degradacion(de0, ta0, gam0, de_fin, ta_fin, gam_fin, G_fin, zc)


AZUL, NARANJA, GRIS = "#257de0", "#f47230", "#6b6b6b"


def ejes(ax, xlabel):
    ax.set_ylim(30, 0)
    ax.set_xlabel(xlabel)
    ax.axhline(15, color=GRIS, lw=0.8, ls=":")
    ax.grid(True, color="#e3e3e3", lw=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def graficar_modos(perfiles):
    fig, axs = plt.subplots(1, 2, figsize=(8, 4.6), sharey=True)
    for n, color in ((1, AZUL), (2, NARANJA)):
        T, de, ta = perfiles[n]
        axs[0].plot(de * 100, Z, color=color, lw=2, label=f"Modo {n} (T = {T:.3f} s)")
        axs[1].plot(ta / 1000, Z, color=color, lw=2, label=f"Modo {n}")
    ejes(axs[0], "Desplazamiento δ (cm)")
    ejes(axs[1], "Esfuerzo cortante τ (kPa)")
    axs[0].axvline(0, color=GRIS, lw=0.8)
    axs[1].axvline(0, color=GRIS, lw=0.8)
    axs[0].set_ylabel("Profundidad (m)")
    axs[0].text(axs[0].get_xlim()[1], 15, "E1 / E2 ", ha="right", va="bottom", fontsize=8, color=GRIS)
    axs[0].legend(frameon=False, fontsize=9, loc="lower right")
    fig.suptitle("Modos 1 y 2 con Gmax (sin degradar)", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG / "zeevaert_modos.png", dpi=200)
    plt.close(fig)


def graficar_degradacion(de0, ta0, gam0, de_f, ta_f, gam_f, G_f, zc):
    fig, axs = plt.subplots(1, 4, figsize=(11, 4.6), sharey=True)
    pasos = (("Gmax (paso 0)", NARANJA, de0, ta0, gam0, GMAX),
             ("Degradado (convergido)", AZUL, de_f, ta_f, gam_f, G_f))
    for nombre, color, de, ta, gam, G in pasos:
        axs[0].plot(de * 100, Z, color=color, lw=2, label=nombre)
        axs[1].step(gam, zc, where="mid", color=color, lw=2)
        axs[2].step(G / 1e6, zc, where="mid", color=color, lw=2)
        axs[3].plot(ta / 1000, Z, color=color, lw=2)
    for ax, lab in zip(axs, ("Desplazamiento δ (cm)", "Deformación γ (%)",
                             "Módulo G (MPa)", "Esfuerzo cortante τ (kPa)")):
        ejes(ax, lab)
    axs[0].set_ylabel("Profundidad (m)")
    axs[0].legend(frameon=False, fontsize=9, loc="lower right")
    fig.suptitle("Modo 1: sin degradar y con degradación de G", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG / "zeevaert_degradacion.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
