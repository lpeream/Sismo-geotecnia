"""Espectros objetivo en roca para subir al PEER NGA-West2 (Entrega 3, punto 4).

Genera dos archivos .txt de dos columnas (T en s, Sa en g), sin encabezado,
que es el formato de "Espectro definido por el usuario" del PEER:
  - NSR-10, Neiva, perfil B (roca): Aa = Av = 0.25, Fa = Fv = 1, I = 1
    (el mismo de la Entrega 1, codigo/ajuste_espectral.py).
  - Espectro en roca de la amenaza de la Entrega 2 (Tabla 9 de ese informe):
    PGA = 0.196 g, meseta 0.481 g, T0 = 0.10 s, TC = 0.28 s.
Los dos van en roca porque los registros del PEER se buscan con Vs30 de roca y
DEEPSOIL los aplica en la base del perfil.
"""
from pathlib import Path

import numpy as np

SALIDA = Path(__file__).resolve().parents[1] / "datos" / "sismos_peer"

# Periodos: 0.01 a 10 s en escala logarítmica, más las esquinas de cada espectro
T = np.unique(np.round(np.r_[np.logspace(-2, 1, 60), 0.1, 0.28, 0.48, 2.4], 4))


def nsr10_roca(T, Aa=0.25, Av=0.25, Fa=1.0, Fv=1.0, I=1.0):
    T0 = 0.1 * Av * Fv / (Aa * Fa)
    TC = 0.48 * Av * Fv / (Aa * Fa)
    TL = 2.4 * Fv
    return np.select(
        [T < T0, T <= TC, T <= TL],
        [2.5 * Aa * Fa * I * (0.4 + 0.6 * T / T0), 2.5 * Aa * Fa * I, 1.2 * Av * Fv * I / T],
        1.2 * Av * Fv * TL * I / T ** 2,
    )


def amenaza_entrega2(T, pga=0.1964, samax=0.4810, T0=0.10, TC=0.28):
    return np.select([T < T0, T <= TC], [pga + (samax - pga) * T / T0, samax], samax * TC / T)


def guardar(nombre, sa):
    SALIDA.mkdir(parents=True, exist_ok=True)
    ruta = SALIDA / nombre
    np.savetxt(ruta, np.c_[T, sa], fmt="%.4f", delimiter=",")
    print(f"{ruta.name}: {len(T)} puntos, Sa max = {sa.max():.3f} g")


if __name__ == "__main__":
    guardar("espectro_objetivo_NSR10_roca.txt", nsr10_roca(T))
    guardar("espectro_objetivo_amenaza_E2_roca.txt", amenaza_entrega2(T))
