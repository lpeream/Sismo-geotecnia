"""Figuras de los puntos 5 a 7 del informe (estilo de las gráficas de Excel).

Lee los CSV de datos/deepsoil/resultados/ (los genera postproceso_deepsoil.py) y
escribe en figuras/:
  perfiles_deepsoil.png, deepsoil_vs_zeevaert.png,
  espectros_deepsoil_vs_nsr10.png, licuacion_fs_deepsoil.png

Uso (desde la raíz del repo):  python Entrega_03/codigo/figuras_deepsoil.py
Requiere numpy, pandas y matplotlib (la fuente Carlito es la de Calibri; si no
está instalada se usa la de matplotlib por defecto).
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MultipleLocator

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
import zeevaert as zv  # noqa: E402

RES = AQUI.parent / "datos" / "deepsoil" / "resultados"
FIG = AQUI.parent / "figuras"
GR, GRID = "#595959", "#D9D9D9"
plt.rcParams.update({
    "font.family": ["Carlito", "DejaVu Sans"], "font.size": 13, "axes.labelsize": 13.5,
    "text.color": GR, "axes.labelcolor": GR, "xtick.color": GR, "ytick.color": GR,
    "xtick.labelsize": 12, "ytick.labelsize": 12, "axes.edgecolor": GRID, "axes.linewidth": 0.9,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "axes.axisbelow": True,
    "xtick.major.size": 0, "ytick.major.size": 0, "legend.frameon": False,
    "savefig.dpi": 300, "savefig.bbox": "tight", "axes.unicode_minus": False, "figure.facecolor": "white"})

M = ["Iwate", "Northridge", "Iquique"]
COL = {"Iwate": "#1F4E79", "Northridge": "#C0504D", "Iquique": "#70AD47"}
LAB = {k: f"DEEPSOIL, {k}" for k in M}


def com(d):
    return FuncFormatter(lambda v, p: f"{v:.{d}f}".replace(".", ","))


def leer(nombre):
    return {k: pd.read_csv(RES / f"{k.lower()}_{nombre}.csv") for k in M}


def eje_prof(ax, titulo, primero=False, pad=30):
    ax.set_ylim(30, 0)
    ax.yaxis.set_major_locator(MultipleLocator(5))
    ax.yaxis.set_major_formatter(com(0))
    ax.xaxis.tick_top()
    ax.set_title(titulo, fontsize=13, pad=pad, color=GR)
    for s in ax.spines.values():
        s.set_visible(False)
    if primero:
        ax.set_ylabel("Profundidad z (m)", fontsize=13.5)
    else:
        ax.tick_params(labelleft=False)
    ax.axhline(15, color="#7F7F7F", lw=0.9, ls=(0, (3, 3)))


def leyenda(fig, ncol, fs=12):
    h, l = [], []
    for a in fig.axes:
        for hh, ll in zip(*a.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh); l.append(ll)
    fig.legend(h, l, loc="lower center", ncol=ncol, fontsize=fs, bbox_to_anchor=(0.5, 0.0),
               handlelength=2.2, columnspacing=1.6)


def main():
    FIG.mkdir(exist_ok=True)
    P, D, S = leer("perfil"), leer("desplazamiento_relativo"), leer("espectro_superficie")
    G = {k: v.iloc[:21] for k, v in leer("G_secante").items()}
    L = pd.read_csv(RES / "licuacion_deepsoil.csv")
    Z = pd.read_csv(RES / "zeevaert_licuacion.csv")
    nsr = pd.read_csv(RES / "espectro_nsr10_neiva.csv")

    # 1. perfiles
    fig, axs = plt.subplots(1, 3, figsize=(8.2, 5.4), sharey=True)
    for k in M:
        p = P[k]
        kw = dict(color=COL[k], lw=1.7, marker="o", ms=3.8, label=LAB[k])
        axs[0].plot(p.PGA_g, p.z_pga, **kw)
        axs[1].plot(p.gmax_pct, p.z_str, **kw)
        axs[2].plot(0.65 * p.tau_over_sigv, p.z_csr, **kw)
    for i, (a, t) in enumerate(zip(axs, ["PGA (g)", "γmax (%)", "CSR = 0,65 τmax/σ'v"])):
        eje_prof(a, t, primero=(i == 0))
        a.xaxis.set_major_formatter(com(1)); a.tick_params(labelsize=11.5)
    for a, lim, st in zip(axs, [1.0, 0.8, 1.4], [0.5, 0.4, 0.7]):
        a.set_xlim(0, lim); a.xaxis.set_major_locator(MultipleLocator(st))
    fig.subplots_adjust(left=0.1, right=0.98, top=0.86, bottom=0.16, wspace=0.12)
    leyenda(fig, 3); fig.savefig(FIG / "perfiles_deepsoil.png"); plt.close(fig)

    # 2. DEEPSOIL contra Zeevaert (modos 1 y 2, Aa = 0.25, Fa = 1.3)
    zz = {}
    for n in (1, 2):
        _, T = zv.resolver(n, 0.25, 1.3)
        dl, _ = zv.perfil(T, 0.25, 1.3)
        zz[n] = (T, np.abs(dl) * 1000)
    fig, axs = plt.subplots(1, 2, figsize=(7.8, 5.8), sharey=True)
    zs = np.arange(0, 31)
    for k in M:
        axs[0].plot(D[k].delta_rel_max_mm, D[k].z_top_m, color=COL[k], lw=1.7, marker="o", ms=3.8, label=LAB[k])
        axs[1].plot(G[k].G_sec_MPa, G[k].z_m, color=COL[k], lw=1.7, marker="o", ms=3.8)
    axs[0].plot(zz[1][1], zs, color="#404040", lw=1.6, ls="--",
                label=f"Zeevaert, modo 1 (T = {zz[1][0]:.3f} s)".replace(".", ","))
    axs[0].plot(zz[2][1], zs, color="#404040", lw=1.8, ls=":",
                label=f"Zeevaert, modo 2 (T = {zz[2][0]:.3f} s)".replace(".", ","))
    axs[1].plot([42.66, 42.66, 282.55, 282.55], [0, 15, 15, 30], color="#404040", lw=1.6, ls="--")
    eje_prof(axs[0], "Desplazamiento relativo\na la roca (mm)", primero=True, pad=34)
    eje_prof(axs[1], "Módulo de rigidez\nG (MPa)", pad=34)
    for a, lim, st in zip(axs, [70, 300], [20, 100]):
        a.xaxis.set_major_formatter(com(0)); a.set_xlim(0, lim); a.xaxis.set_major_locator(MultipleLocator(st))
    fig.subplots_adjust(left=0.11, right=0.97, top=0.84, bottom=0.2, wspace=0.1)
    leyenda(fig, 2, 11.5); fig.savefig(FIG / "deepsoil_vs_zeevaert.png"); plt.close(fig)

    # 3. espectros
    fig, ax = plt.subplots(figsize=(7.6, 5.0))
    for k in M:
        ax.plot(S[k]["T"], S[k]["PSA_surface_g"], color=COL[k], lw=1.7, label=LAB[k])
    ax.plot(nsr["T_s"], nsr["Sa_NSR10_perfilD_g"], color="#404040", lw=2.2, ls="--", label="NSR-10, perfil D (superficie)")
    ax.plot(nsr["T_s"], nsr["Sa_roca_E2_g"], color="#7F7F7F", lw=2.2, ls=":", label="Roca, PGA475 = 0,196 g (Entrega 2)")
    ax.set_xlim(0, 2.5); ax.set_ylim(0, 3.5)
    ax.xaxis.set_major_locator(MultipleLocator(0.5)); ax.yaxis.set_major_locator(MultipleLocator(0.5))
    ax.xaxis.set_major_formatter(com(1)); ax.yaxis.set_major_formatter(com(1))
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xlabel("Periodo T (s)", fontweight="bold"); ax.set_ylabel("Sa en superficie (g)", fontweight="bold")
    ax.set_title("Espectro de aceleración en superficie (5 % de amortiguamiento)", fontsize=14, pad=10)
    fig.subplots_adjust(left=0.1, right=0.97, top=0.91, bottom=0.3)
    leyenda(fig, 2); fig.savefig(FIG / "espectros_deepsoil_vs_nsr10.png"); plt.close(fig)

    # 4. factor de seguridad
    fig, ax = plt.subplots(figsize=(6.8, 6.6))
    for k in M:
        d = L[L.sismo == k]; d = d[np.isfinite(d.FS)]
        ax.plot(d.FS, d.z_m, color=COL[k], lw=1.7, marker="o", ms=3.8, label=LAB[k])
    for n, ls in ((1, "--"), (2, ":")):
        z2 = Z[(Z.modo == n) & np.isfinite(Z.FS)]
        ax.plot(z2.FS, z2.z_m, color="#404040", lw=1.7, ls=ls, label=f"Zeevaert, modo {n}")
    ax.axvline(1, color="#C00000", lw=1.8); ax.text(1.1, 0.9, "FS = 1", color="#C00000", fontsize=13)
    ax.set_xscale("log"); ax.set_xlim(0.05, 20); ax.set_xticks([0.1, 1, 10])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:g}".replace(".", ",")))
    ax.minorticks_off(); ax.set_ylim(15, 0)
    ax.yaxis.set_major_locator(MultipleLocator(1)); ax.yaxis.set_major_formatter(com(0))
    ax.xaxis.tick_top(); ax.set_ylabel("Profundidad z (m)")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title("Factor de seguridad contra licuación (escala log)", fontsize=14, pad=28)
    fig.subplots_adjust(left=0.12, right=0.97, top=0.89, bottom=0.22)
    leyenda(fig, 2); fig.savefig(FIG / "licuacion_fs_deepsoil.png"); plt.close(fig)
    print("figuras escritas en", FIG)


if __name__ == "__main__":
    main()
