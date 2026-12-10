"""Figuras nuevas de los puntos 4 y 5 del informe.

  registros_escalados.png         acelerogramas de entrada escalados a 0.25 g y sus espectros
  resultados_deepsoil_4paneles.png  desplazamiento, G, deformacion y cortante con la profundidad

Uso (desde la raiz del repo, despues de postproceso_deepsoil.py):
  python Entrega_03/codigo/figuras_registros_y_resultados.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figuras_deepsoil as fd  # noqa: E402

RES, FIG, M, COL, GR, GRID = fd.RES, fd.FIG, fd.M, fd.COL, fd.GR, fd.GRID
com = fd.com


def registros():
    nsr = pd.read_csv(RES / "espectro_nsr10_neiva.csv")
    fig = plt.figure(figsize=(12.5, 6.6))
    gs = fig.add_gridspec(3, 2, width_ratios=[1.25, 1], hspace=0.55, wspace=0.28)
    for i, k in enumerate(M):
        a = pd.read_csv(RES / f"{k.lower()}_acelerograma_escalado.csv")
        ax = fig.add_subplot(gs[i, 0])
        ax.plot(a.t_s, a.a_g, color=COL[k], lw=0.6)
        ax.set_xlim(0, a.t_s.iloc[-1]); ax.set_ylim(-0.3, 0.3)
        ax.yaxis.set_major_locator(MultipleLocator(0.15)); ax.yaxis.set_major_formatter(com(2))
        ax.set_title(f"{k}   (PGA = {np.abs(a.a_g).max():.2f} g)", fontsize=13, loc="left", color=GR)
        ax.set_ylabel("a (g)")
        if i == 2:
            ax.set_xlabel("Tiempo (s)")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    ax = fig.add_subplot(gs[:, 1])
    for k in M:
        e = pd.read_csv(RES / f"{k.lower()}_espectro_entrada.csv")
        ax.plot(e["T"], e.PSA_input_g, color=COL[k], lw=1.6, label=k)
    ax.plot(nsr["T_s"], nsr.Sa_NSR10_roca_g, color="#404040", lw=2.0, ls="--", label="NSR-10 en roca")
    ax.set_xlim(0, 2); ax.set_ylim(0, 1.4)
    ax.xaxis.set_major_locator(MultipleLocator(0.5)); ax.yaxis.set_major_locator(MultipleLocator(0.2))
    ax.xaxis.set_major_formatter(com(1)); ax.yaxis.set_major_formatter(com(1))
    ax.set_xlabel("Periodo T (s)"); ax.set_ylabel("$S_a$ (g), 5 % de amortiguamiento")
    ax.set_title("Espectros de los registros escalados", fontsize=13, loc="left", color=GR)
    ax.legend(loc="upper right", fontsize=12)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.savefig(FIG / "registros_escalados.png"); plt.close(fig)


def cuatro_paneles():
    fig, axs = plt.subplots(1, 4, figsize=(14, 6.2), sharey=True)
    for k in M:
        d = pd.read_csv(RES / f"{k.lower()}_desplazamiento_relativo.csv")
        g = pd.read_csv(RES / f"{k.lower()}_G_secante.csv").dropna(); g = g[g.z_m <= 29]
        p = pd.read_csv(RES / f"{k.lower()}_perfil.csv")
        st = p[["z_str", "gmax_pct"]].dropna(); st = st[st.z_str <= 30]
        cs = p[["z_csr", "tau_over_sigv", "sig_v_kPa"]].dropna()
        # el esfuerzo vertical efectivo de la columna "sig_v_kPa" esta en otros z: se interpola
        z_s = p[["z_sig", "sig_v_kPa"]].dropna()
        cs = cs[cs.z_csr <= 30]
        tau = cs.tau_over_sigv.values * np.interp(cs.z_csr, z_s.z_sig, z_s.sig_v_kPa)
        kw = dict(color=COL[k], lw=1.9, marker="o", ms=3.2, label=f"DEEPSOIL, {k}")
        axs[0].plot(d.delta_rel_max_mm, d.z_top_m, **kw)
        axs[1].plot(g.G_sec_MPa, g.z_m, **kw)
        axs[2].plot(st.gmax_pct, st.z_str, **kw)
        axs[3].plot(tau, cs.z_csr, **kw)
    for i, (ax, t) in enumerate(zip(axs, ["(a) Desplazamiento relativo\na la roca (mm)", "(b) Módulo secante G (MPa)",
                                          "(c) Deformación cortante\nmáxima (%)", "(d) Esfuerzo cortante\nmáximo (kPa)"])):
        fd.eje_prof(ax, t, primero=(i == 0), pad=36)
    axs[1].set_xlim(0, 300)
    fd.leyenda(fig, 3)
    fig.savefig(FIG / "resultados_deepsoil_4paneles.png"); plt.close(fig)


if __name__ == "__main__":
    registros(); cuatro_paneles()
    print("figuras escritas")
