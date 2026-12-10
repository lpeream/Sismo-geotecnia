"""Picos de la función de transferencia superficie/afloramiento con las propiedades finales de DEEPSOIL.

Usa el G secante de cada capa (<sismo>_G_secante.csv) y el amortiguamiento de las curvas
a la deformación efectiva 0.65*gamma_max (<sismo>_perfil.csv), sobre roca elástica
(Vs = 1000 m/s, gamma = 22 kN/m3, 1 %). Es el mismo cálculo lineal equivalente de DEEPSOIL
en su última iteración, así que reproduce su relación de amplitudes de Fourier.

Uso (desde la raíz del repo):  python Entrega_03/codigo/picos_transferencia.py
"""
from pathlib import Path
import numpy as np
import pandas as pd

AQUI = Path(__file__).resolve().parent
DS = AQUI.parent / "datos" / "deepsoil"
G_W = 9.81
SISMOS = ["Iwate", "Northridge", "Iquique"]


def curva(nombre):
    c = np.loadtxt(DS / "entradas" / nombre)
    return c[:, 0], c[:, 2]


def capas():
    p = pd.read_csv(DS / "entradas" / "perfil_deepsoil.txt", sep="\t", header=None,
                    names=["nombre", "h", "gam", "vs"])
    return p


def transferencia(h, rho, G, xi, rho_r, vs_r, xi_r, f):
    """Amplificación superficie / afloramiento rocoso (Kramer, 1996)."""
    w = 2 * np.pi * f
    Gs = G * (1 + 2j * xi)
    vs = np.sqrt(Gs / rho)
    Gr = rho_r * vs_r ** 2 * (1 + 2j * xi_r)
    vr = np.sqrt(Gr / rho_r)
    A, B = np.ones_like(w, complex), np.ones_like(w, complex)
    for hi, ri, Gi, vi, rn, Gn, vn in zip(h, rho, Gs, vs, list(rho[1:]) + [rho_r],
                                          list(Gs[1:]) + [Gr], list(vs[1:]) + [vr]):
        k = w / vi
        alfa = (ri * vi) / (rn * vn)
        e1, e2 = np.exp(1j * k * hi), np.exp(-1j * k * hi)
        A, B = 0.5 * A * (1 + alfa) * e1 + 0.5 * B * (1 - alfa) * e2, \
               0.5 * A * (1 - alfa) * e1 + 0.5 * B * (1 + alfa) * e2
    return np.abs(2.0 / (2.0 * A))


def picos(x, y, n=3):
    i = np.where((y[1:-1] > y[:-2]) & (y[1:-1] > y[2:]))[0] + 1
    return [(x[j], y[j]) for j in i[:n]]


def main():
    p = capas()
    suelo = p.iloc[:-1]
    roca = p.iloc[-1]
    h = suelo.h.values
    rho = suelo.gam.values / G_W
    arena = np.array([n.startswith("Arena") for n in suelo.nombre])
    ga, da = curva("curva_E1_arena.txt")
    gc, dc = curva("curva_E2_arcilla_zhang.txt")
    f = np.linspace(0.2, 15, 30000)
    filas = []
    for s in SISMOS:
        G = pd.read_csv(DS / "resultados" / f"{s.lower()}_G_secante.csv").G_sec_MPa.values[:len(h)] * 1000
        per = pd.read_csv(DS / "resultados" / f"{s.lower()}_perfil.csv")
        gef = 0.65 * per.gmax_pct.values[:len(h)]
        xi = np.where(arena, np.interp(np.log10(gef), np.log10(ga), da),
                      np.interp(np.log10(gef), np.log10(gc), dc)) / 100
        r = transferencia(h, rho, G, xi, roca.gam / G_W, roca.vs, 0.01, f)
        pk = picos(f, r)
        filas.append([s] + [v for fp, a in pk[:2] for v in (fp, 1 / fp, a)])
        print(s, " | ".join(f"modo {i+1}: {fp:.2f} Hz = {1/fp:.3f} s, amplitud {a:.1f}" for i, (fp, a) in enumerate(pk)))
    out = pd.DataFrame(filas, columns=["sismo", "f1_Hz", "T1_s", "amp1", "f2_Hz", "T2_s", "amp2"])
    out.to_csv(DS / "resultados" / "picos_transferencia.csv", index=False)


if __name__ == "__main__":
    main()
