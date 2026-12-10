"""Postproceso de los resultados de DEEPSOIL (puntos 5 a 7 del informe).

Lee los Excel exportados desde DEEPSOIL (Results > Export Output to Excel) y
genera, en datos/deepsoil/resultados/:
  <sismo>_perfil.csv                    PGA, deformacion maxima y tau_max/sigma'_v por capa
  <sismo>_acelerograma_escalado.csv     acelerograma de entrada escalado a 0.25 g
  <sismo>_espectro_superficie.csv       Sa (5 %) en superficie
  <sismo>_espectro_entrada.csv          Sa (5 %) del movimiento de entrada
  <sismo>_desplazamiento_relativo.csv   desplazamiento maximo respecto a la roca (mm)
  <sismo>_G_secante.csv                 G = tau_max / gamma_max por capa (MPa)
  licuacion_deepsoil.csv                CSR, Vs1, CRR y FS de la arena

Uso (desde la raiz del repo):
  python Entrega_03/codigo/postproceso_deepsoil.py

Requiere numpy, pandas y openpyxl. Los .xlsx pesan decenas de MB y no se suben
al repositorio (ver datos/resultados/.gitignore); se vuelven a generar en DEEPSOIL.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import openpyxl

BASE = Path(__file__).resolve().parents[1] / "datos"
XLSX = BASE / "resultados"
OUT = BASE / "deepsoil" / "resultados"

# nombre del sismo -> (archivo Excel, Mw)
SISMOS = {
    "iwate": ("Iwate_PGA025.xlsx", 6.9),
    "northridge": ("Northridge_PGA025.xlsx", 6.69),
    "iquique": ("Iquique_PGA025.xlsx", 8.2),
}
# 15 capas de arena de 1 m y 6 de arcilla de 2.5 m (la capa 22 es la roca)
ESPESOR = np.array([1.0] * 15 + [2.5] * 6)
PA = 101.3          # kPa
VS1_LIM = 217.0     # m/s, finos cercanos a 10 %


def msf(mw):
    return 10 ** 2.24 / mw ** 2.56


def crr_vs(vs1):
    """CRR7.5 por Vs1 (Andrus y Stokoe, 2000)."""
    return np.where(
        vs1 < VS1_LIM,
        0.022 * (vs1 / 100) ** 2 + 2.8 * (1 / (VS1_LIM - vs1) - 1 / VS1_LIM),
        np.inf,
    )


def leer_espectro(ws, col_t, col_s):
    t, s = [], []
    for fila in ws.iter_rows(min_row=2, values_only=True):
        if fila[col_t] is None:
            break
        t.append(fila[col_t])
        s.append(fila[col_s])
    return np.array(t, float), np.array(s, float)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    liq = []
    for nombre, (archivo, mw) in SISMOS.items():
        ruta = XLSX / archivo
        if not ruta.exists():
            print(f"falta {ruta}, se omite")
            continue
        wb = openpyxl.load_workbook(ruta, read_only=True, data_only=True)

        # --- hoja Profile ---
        filas = list(wb["Profile"].iter_rows(min_row=3, values_only=True))
        df = pd.DataFrame(filas).dropna(how="all")
        perfil = pd.DataFrame({
            "z_sig": df[0], "sig_v_kPa": df[1],
            "z_pga": df[3], "PGA_g": df[4],
            "z_str": df[9], "gmax_pct": df[10],
            "z_csr": df[12], "tau_over_sigv": df[13],
        })
        perfil.to_csv(OUT / f"{nombre}_perfil.csv", index=False)

        # --- acelerograma de entrada (ya escalado en DEEPSOIL) ---
        ta, aa = [], []
        for fila in wb["Input Motion"].iter_rows(min_row=2, values_only=True):
            if fila[0] is None:
                break
            ta.append(fila[0]); aa.append(fila[1])
        pd.DataFrame({"t_s": ta, "a_g": aa}).to_csv(
            OUT / f"{nombre}_acelerograma_escalado.csv", index=False)

        # --- espectros (periodo, PSA) ---
        t, s = leer_espectro(wb["Layer1"], 6, 7)
        pd.DataFrame({"T": t, "PSA_surface_g": s}).to_csv(
            OUT / f"{nombre}_espectro_superficie.csv", index=False)
        t, s = leer_espectro(wb["Input Motion"], 3, 4)
        pd.DataFrame({"T": t, "PSA_input_g": s}).to_csv(
            OUT / f"{nombre}_espectro_entrada.csv", index=False)

        # --- desplazamiento relativo a la roca: deformacion x espesor, de abajo hacia arriba ---
        eps = []
        for j in range(1, 22):
            col = [f[2] for f in wb[f"Layer{j}"].iter_rows(min_row=2, values_only=True)
                   if f[2] is not None]
            eps.append(np.array(col, float) / 100.0)
        n = min(len(e) for e in eps)
        eps = np.array([e[:n] for e in eps])
        acum = np.cumsum((eps * ESPESOR[:, None])[::-1], axis=0)[::-1]
        z_top = np.concatenate([[0], np.cumsum(ESPESOR)])[:-1]
        d = pd.DataFrame({"z_top_m": z_top,
                          "delta_rel_max_mm": np.abs(acum).max(axis=1) * 1000})
        d.loc[len(d)] = [30.0, 0.0]
        d.to_csv(OUT / f"{nombre}_desplazamiento_relativo.csv", index=False)

        # --- modulo secante ---
        tau = perfil.tau_over_sigv * perfil.sig_v_kPa
        g = tau / (perfil.gmax_pct / 100) / 1000
        pd.DataFrame({"z_m": perfil.z_str, "G_sec_MPa": g}).to_csv(
            OUT / f"{nombre}_G_secante.csv", index=False)

        # --- licuacion (arena: primeras 15 capas) ---
        a = perfil.iloc[:15]
        sv, ratio, z = a.sig_v_kPa.values, a.tau_over_sigv.values, a.z_sig.values
        csr = 0.65 * ratio
        vs1 = 150 * (PA / sv) ** 0.25
        crr = crr_vs(vs1)
        fs = crr / (csr / msf(mw))
        for i in range(15):
            liq.append([nombre.capitalize(), mw, round(msf(mw), 3), z[i], sv[i],
                        ratio[i], csr[i], vs1[i], crr[i], fs[i]])
        print(f"{nombre}: PGA superficie {perfil.PGA_g.iloc[0]:.3f} g, "
              f"FS minimo {np.nanmin(fs[np.isfinite(fs)]):.2f}")

    if liq:
        pd.DataFrame(liq, columns=[
            "sismo", "Mw", "MSF", "z_m", "sigma_v_eff_kPa", "tau_max_over_sigma_v",
            "CSR", "Vs1_m_s", "CRR75", "FS"]).to_csv(OUT / "licuacion_deepsoil.csv", index=False)


if __name__ == "__main__":
    sys.exit(main())
