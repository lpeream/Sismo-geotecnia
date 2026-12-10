"""Punto 7: relaciones cíclicas RCA y RCR y factor de seguridad en todo el perfil (0 a 30 m).

RCA = 0.65 * tau_max / sigma'_v / MSF   (tau_max de DEEPSOIL o de Zeevaert; MSF lleva el sismo a Mw 7.5)
RCR = (c' + sigma'_v * tan(phi')) / sigma'_v   (parametros del triaxial CU, Tabla 4)
FS  = RCR / RCA

Lee datos/deepsoil/resultados/<sismo>_perfil.csv (los genera postproceso_deepsoil.py)
y escribe licuacion_perfil_completo.csv ahi mismo y las figuras
rcr_rca_perfil.png y fs_perfil.png en figuras/.
Uso (desde la raiz del repo):  python Entrega_03/codigo/licuacion_rcr_rca.py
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

RES = AQUI.parent / "datos" / "deepsoil" / "resultados" if (AQUI.parent / "datos").exists() else AQUI.parent / "res"
FIG = AQUI.parent / "figuras"
GW = 9.81
SISMOS = {"Iwate": 6.9, "Northridge": 6.69, "Iquique": 8.2}
# triaxial CU (Tabla 4): arena 0-15 m, arcilla 15-30 m
PHI = {"arena": 18.0, "arcilla": 1.0}
COH = {"arena": 0.0, "arcilla": 69.0}
GAM = {"arena": 18.6, "arcilla": 18.7}


def msf(mw):
    return min(6.9 * np.exp(-mw / 4) - 0.058, 1.8)


def sigma_ef(z):
    z = np.asarray(z, float)
    s = np.where(z <= 15, (GAM["arena"] - GW) * z, (GAM["arena"] - GW) * 15 + (GAM["arcilla"] - GW) * (z - 15))
    return s


def rcr(z):
    z = np.asarray(z, float); s = sigma_ef(z)
    arena = z <= 15
    c = np.where(arena, COH["arena"], COH["arcilla"])
    t = np.where(arena, np.tan(np.radians(PHI["arena"])), np.tan(np.radians(PHI["arcilla"])))
    return (c + s * t) / s


def tabla():
    filas = []
    for k, mw in SISMOS.items():
        d = pd.read_csv(RES / f"{k.lower()}_perfil.csv")
        d = d[d.z_csr <= 30]
        z = d.z_csr.values; s = sigma_ef(z)
        rca = 0.65 * d.tau_over_sigv.values / msf(mw)
        for zi, si, ra, rc in zip(z, s, rca, rcr(z)):
            filas.append([f"DEEPSOIL {k}", mw, round(msf(mw), 3), zi, si, ra, rc, rc / ra])
    for n in (1, 2):
        Tn, T = zv.resolver(n)
        dl, tau = zv.perfil(T, 0.25, 1.3)
        z = np.arange(1, 31, dtype=float); s = sigma_ef(z)
        rca = 0.65 * np.abs(tau[1:31]) / s / msf(7.5)
        for zi, si, ra, rc in zip(z, s, rca, rcr(z)):
            filas.append([f"Zeevaert modo {n}", 7.5, round(msf(7.5), 3), zi, si, ra, rc, rc / ra])
    return pd.DataFrame(filas, columns=["metodo", "Mw", "MSF", "z_m", "sigma_v_eff_kPa", "RCA", "RCR", "FS"])


GR, GRID = "#595959", "#D9D9D9"
plt.rcParams.update({
    "font.family": ["Carlito", "DejaVu Sans"], "font.size": 13, "axes.labelsize": 13.5,
    "text.color": GR, "axes.labelcolor": GR, "xtick.color": GR, "ytick.color": GR,
    "xtick.labelsize": 12, "ytick.labelsize": 12, "axes.edgecolor": GRID, "axes.linewidth": 0.9,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "axes.axisbelow": True,
    "xtick.major.size": 0, "ytick.major.size": 0, "legend.frameon": False,
    "savefig.dpi": 300, "savefig.bbox": "tight", "axes.unicode_minus": False, "figure.facecolor": "white"})
COL = {"DEEPSOIL Iwate": "#1F4E79", "DEEPSOIL Northridge": "#C0504D", "DEEPSOIL Iquique": "#70AD47",
       "Zeevaert modo 1": "#404040", "Zeevaert modo 2": "#404040"}
LS = {"Zeevaert modo 1": "--", "Zeevaert modo 2": ":"}


def com(v, p):
    return f"{v:g}".replace(".", ",")


def estilo(ax, xlabel):
    ax.set_ylim(30, 0); ax.yaxis.set_major_locator(MultipleLocator(5))
    ax.yaxis.set_major_formatter(FuncFormatter(com)); ax.xaxis.tick_top()
    ax.xaxis.set_label_position("top"); ax.set_xlabel(xlabel); ax.set_ylabel("Profundidad z (m)")
    ax.xaxis.set_major_formatter(FuncFormatter(com))
    for s in ax.spines.values():
        s.set_visible(False)
    ax.axhline(15, color="#7F7F7F", lw=0.9, ls=(0, (3, 3)))
    ax.text(0.99, 15.6, "arcilla", transform=ax.get_yaxis_transform(), ha="right", va="top", fontsize=11)
    ax.text(0.99, 14.4, "arena", transform=ax.get_yaxis_transform(), ha="right", va="bottom", fontsize=11)


def figuras(T):
    z = np.linspace(0.25, 30, 300)
    # 1. RCR y RCA
    fig, ax = plt.subplots(figsize=(6.8, 7.0))
    zc = np.concatenate([np.linspace(0.05, 15, 150), [15, 15.0001], np.linspace(15.05, 30, 150)])
    ax.plot(rcr(zc), zc, color="black", lw=2.2, label="RCR (triaxial CU)")
    for m, g in T.groupby("metodo", sort=False):
        ax.plot(g.RCA, g.z_m, color=COL[m], lw=1.7, ls=LS.get(m, "-"), marker="o", ms=3.2, label=f"RCA, {m}")
    ax.set_xlim(0, 1.6); ax.set_xticks(np.arange(0, 1.61, 0.2)); estilo(ax, "RCR y RCA")
    fig.subplots_adjust(left=0.12, right=0.97, top=0.9, bottom=0.2)
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, fontsize=11.5, bbox_to_anchor=(0.5, 0.0))
    fig.savefig(FIG / "rcr_rca_perfil.png"); plt.close(fig)
    # 2. FS
    fig, ax = plt.subplots(figsize=(6.8, 7.0))
    ax.axvspan(1, 1.2, color="#FFD966", alpha=0.6, lw=0)
    ax.axvline(1, color="#C00000", lw=1.8); ax.axvline(1.2, color="#BF9000", lw=1.4)
    for m, g in T.groupby("metodo", sort=False):
        ax.plot(g.FS, g.z_m, color=COL[m], lw=1.7, ls=LS.get(m, "-"), marker="o", ms=3.2, label=m)
    ax.set_xlim(0, 4); ax.set_xticks(np.arange(0, 4.1, 0.5)); estilo(ax, "Factor de seguridad FS = RCR / RCA")
    fig.subplots_adjust(left=0.12, right=0.97, top=0.9, bottom=0.2)
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, fontsize=11.5, bbox_to_anchor=(0.5, 0.0))
    fig.savefig(FIG / "fs_perfil.png"); plt.close(fig)


if __name__ == "__main__":
    T = tabla()
    T.to_csv(RES / "licuacion_perfil_completo.csv", index=False)
    figuras(T)
    for m, g in T.groupby("metodo", sort=False):
        a, c = g[g.z_m <= 15], g[g.z_m > 15]
        def rango(x):
            u = x[x.FS < 1]
            return f"FS<1 en {u.z_m.min():.1f}-{u.z_m.max():.1f} m" if len(u) else "sin FS<1"
        print(f"{m:22s} MSF {g.MSF.iloc[0]:.3f} | arena FS {a.FS.min():.2f}-{a.FS.max():.2f} ({rango(a)}, n<1={int((a.FS<1).sum())}, 1-1.2={int(((a.FS>=1)&(a.FS<=1.2)).sum())}) | arcilla FS {c.FS.min():.2f}-{c.FS.max():.2f} ({rango(c)}, n<1={int((c.FS<1).sum())}, 1-1.2={int(((c.FS>=1)&(c.FS<=1.2)).sum())})")
