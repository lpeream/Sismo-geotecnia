# Entrega 03: análisis de sitio (20 %)

Perfil de suelo de 30 m en Neiva, apoyado sobre roca con el movimiento
determinado en la Entrega 02 (PGA de 475 años en roca = 0.196 g; espectro de
aceleración en roca con meseta de 0.481 g); para DEEPSOIL los tres registros se escalan a 0.25 g. El enunciado y los datos
crudos del down hole están en `recursos/`.

## Puntos del enunciado

1. Perfil estratigráfico, clasificación y propiedades dinámicas de cada estrato.
2. Curvas normalizadas G/Gmax y amortiguamiento por estrato.
3. Desplazamientos y G contra profundidad con el análisis modal de Zeevaert.
4. Tres sismos (fuente cercana, intermedia y lejana), con justificación.
5. Análisis en DEEPSOIL y comparación con Zeevaert.
6. Espectro de aceleración en superficie (DEEPSOIL) frente al de la NSR-10.
7. Potencial de licuación (Zeevaert y DEEPSOIL), con nivel freático en superficie.

## Estructura

- `recursos/`: enunciado, datos y los dos Excel de trabajo, que son la base del
  informe (sus gráficas se exportan a `figuras/`):
  - `DATOS_DOWN_HOLE_Interpretación.xlsx`: registros del down hole y hojas
    `GRÁFICA VP` y `GRÁFICA VS` (registros apilados). En `GRÁFICA VS` están los
    tiempos leídos por canal (T23:U53), el Vs adoptado por estrato (V18:V19),
    las rectas de esas pendientes dibujadas sobre la gráfica (T56:V62) y una
    verificación por regresión (V15:V16).
  - `ensayos_analisis_sitio_Neiva (1).xlsx`: clasificación, granulometría,
    límites y ensayos dinámicos. En `Sheet1` están Vs, γ, ρ y Gmax por estrato
    y las curvas G/Gmax y ξ; en `Perfil Vs`, el perfil y el Vs30; en
    `Seed-Idriss E1` (borrador) la arena frente a Seed e Idriss (1970); en
    `Vucetic-Dobry E2` la arcilla frente a Vucetic y Dobry (1991), con los
    valores de las curvas para IP 0 a 200; en `Zhang 2005 E2` (adoptada) y
    `Darendeli 2001 E2` (sensibilidad) los modelos de la arcilla; en
    `ZEEVAERT Modo 2` el análisis modal del informe (punto 3, n = 2 en P2, T
    ajustado por el método de la secante); `ZEEVAERT Modo 1` es la misma hoja
    con n = 1; se usa solo en la comparación con DEEPSOIL (punto 5) y en la licuación (punto 7).
  - `ZHAN-CURVAS.pdf`: Andrus et al. (2003), FHWA-SC-03-07, Tabla 3.3.
  - `Sismo Geotecnia.pdf`: apuntes de clase del PEER y DEEPSOIL.
  - `DATOS DOWN HOLE 2026.xlsx` (original, no se modifica), enunciado y
    trabajo de referencia.
- `datos/ensayos_laboratorio/`: ensayos del enunciado transcritos a CSV.
- `datos/sismos_peer/`: guía para buscar los sismos en el PEER (`GUIA_PEER.md`)
  y los espectros objetivo en roca para subir (.txt de 2 columnas), que genera
  `codigo/espectro_objetivo_peer.py`.
- `datos/sismos/`: los tres registros (RSN 5618 Iwate, RSN 1091 Northridge, Iquique GO01).
- `datos/deepsoil/entradas/`: perfil, curvas y ajustes para rehacer el modelo en DEEPSOIL.
- `datos/deepsoil/resultados/`: resultados de DEEPSOIL en CSV (perfiles, espectros,
  desplazamientos, módulo G y factor de seguridad). Los Excel completos de DEEPSOIL
  (decenas de MB) quedan en `datos/resultados/` y no se suben (`.gitignore`).
- `codigo/postproceso_deepsoil.py` regenera los CSV desde esos Excel y `codigo/figuras_deepsoil.py`
  dibuja las figuras de los puntos 5 y 6 (estilo de las gráficas de Excel); `figuras_registros_y_resultados.py`
  dibuja los registros escalados y los cuatro paneles de resultados; `licuacion_rcr_rca.py` calcula RCR, RCA y FS
  de DEEPSOIL y Zeevaert; `zeevaert.py` y `nsr10_espectro.py` calculan el modal y el espectro de la norma.
- `figuras/`: figuras del informe (las `*_excel.png` salen de los Excel).
- `informe/`: informe en LaTeX (`entrega_03.tex`, se edita directamente) y su PDF.

## Notas para continuar (puntos 3 a 7)

- **Perfil adoptado (puntos 1 y 2):** dos estratos cortados en 15 m, una
  pendiente por estrato en la gráfica de la onda S. E1, arena con grava y limo
  (SP-SM) de 0 a 15 m: Vs = 150 m/s, γ = 18.6 kN/m3, ρ = 1896 kg/m3,
  Gmax = 42.7 MPa. E2, arcilla CL (CH en la base) de 15 a 30 m: Vs = 385 m/s,
  γ = 18.7 kN/m3, ρ = 1906 kg/m3, Gmax = 282.5 MPa. Vs30 = 216 m/s, perfil
  tipo D. La columna resonante queda por debajo del Gmax del down hole en los
  dos estratos (0.94 y 0.94).
- **Curvas de degradación (punto 2):** la arena (E1) queda con los ensayos
  (columna resonante de 10 m y triaxial cíclico de 5 m, de 0.002 a 10 %). La
  arcilla (E2) no se ajusta a Vucetic y Dobry (los puntos cruzan de IP 15 a
  IP 100 por el confinamiento de 400 kPa) y se completa con Zhang, Holoceno
  (Andrus et al. 2003; IP = 18, RMSE 0.054), con Darendeli (2001) como
  sensibilidad (Tablas 12 y 13 del informe).
- **Zeevaert (punto 3):** un solo análisis con n = 2 (dos estratos), con Gmax:
  T = 0.175 s, δ superficie 2.48 mm (cambia de signo a 6.6 m), τ roca
  60.3 kPa, γ máxima 0.059 % en la arena. Aa = 0.25, Fa = 1.3 (perfil D).
  Con n = 1 la misma hoja da 0.465 s (hoja `ZEEVAERT Modo 1`).
- **Amortiguamiento mínimo:** la columna resonante mide valores muy bajos a
  deformaciones pequeñas (0.02 % en la arcilla, 0.25 % en la arena). La curva
  de IP = 50 arranca en cerca de 1.3 %; revisar qué valor mínimo se usa en el
  programa de respuesta de sitio (la referencia usó 5 % en todas las capas).
- **Programa:** DEEPSOIL ya no se descarga de la Universidad de Illinois; desde
  julio de 2025 es RSSeismic (Rocscience). Confirmar con el profesor.
- **Muestras M3 y M12:** clasificadas como SP-SM, como dice el profesor:
  pasa por el No. 4 el 52.9 % del total. Ojo: con la fracción gruesa (ASTM
  D2487) darían GP-GM (la grava es el 52 % de la fracción gruesa); están en
  el límite. Tienen los mismos datos.
- **Errores por corregir en el Excel de ensayos:** (1) `Sheet1` D14: el
  amortiguamiento de la columna resonante a 0.05 % es 2.05, no 1.05;
  (2) `Granulometría` N4 y N6: D10 de M3 y M12 es 0.078 mm, no 0.8;
  (3) `Resumen clasificación` K: la columna "PI" es la línea A, 0.73(LL−20);
  (4) `Triaxial cíclico M5` I: τ = G·γ/100 (31.8 kPa en el primer ensayo).

## DEEPSOIL y puntos 5 a 7 (hecho)

- **Modelo:** lineal equivalente en el dominio de la frecuencia, 15 capas de arena (1 m) y
  6 de arcilla (2.5 m), nivel freático en superficie, 15 iteraciones, deformación efectiva
  0.65, sin presión de poros. Roca (semiespacio): Vs = 1000 m/s, 22 kN/m3, amortiguamiento 1 %;
  son valores supuestos, no hay ensayos bajo los 30 m. Detalle en `datos/deepsoil/entradas/`.
- **Registros:** los tres se escalaron en DEEPSOIL (pestaña Motions, Scale) a PGA de
  0.25 g en roca (Aa de la NSR-10): Iwate (PGA original 0.160 g, factor 1.56), Northridge
  (0.221 g, factor 1.13) e Iquique (0.363 g, factor 0.69). Quedan guardados como
  `Iwate_NS_PGA025`, `Northridge_VAS000_PGA025` e `Iquique_GO01_PGA025`. El de Iquique es el de
  la estación Chusmiza (GO01, componente N-S, ~180 km), no Limón Verde.
- **Resultados (PGA roca 0.25 g):** PGA en superficie 0.52, 0.63 y 0.68 g (Iwate, Northridge,
  Iquique); deformación máxima en la arena (14.5 m) 0.41, 0.49 y 0.44 %; pico espectral en
  0.53, 0.39 y 0.57 s (1.86, 2.14 y 2.68 g). El espectro NSR-10 (perfil D, Fv = 1.9) queda por
  debajo entre 0.1 y 0.7 s. Frecuencia de cada capa f = Vs/(4h): 37.5 Hz (arena) y 38.5 Hz (arcilla).
- **Licuación (punto 7):** FS = RCR/RCA con RCA = 0.65 tau_max / (sigma'v MSF), MSF = 6.9 exp(-Mw/4) - 0.058
  (el del profesor) y RCR = (c' + sigma'v tan phi')/sigma'v con los parámetros del triaxial CU
  (arena phi' 18°, c' 0; arcilla phi' 1°, c' 69 kPa). Criterio: FS < 1 licúa, 1 a 1.2 marginal,
  > 1.2 no licúa. FS < 1 en toda la arena con los tres registros (mínimos 0.53, 0.47 y 0.29);
  en la arcilla FS de 1.25 a 1.29 con Iwate y Northridge y de 0.85 a 0.90 con Iquique.
- **Para rehacer los resultados:** los Excel nuevos son `Iwate_PGA025.xlsx`,
  `Northridge_PGA025.xlsx` e `Iquique_PGA025.xlsx` en `datos/resultados/` (Results > Export
  Output to Excel, con todas las capas seleccionadas). Luego: `postproceso_deepsoil.py`,
  `figuras_deepsoil.py`, `figuras_registros_y_resultados.py` y `licuacion_rcr_rca.py`.
- **Por confirmar en el grupo:** (1) Fv = 1.9 (interpolado en la tabla A.2.4-4 de la NSR-10);
  (2) los parámetros de la roca (Vs 1000 m/s, 22 kN/m3, 1 %), que son supuestos; (3) el criterio
  de FS marginal entre 1 y 1.2 y el uso de Mw 7.5 con MSF = 1 en Zeevaert; (4) compilar el PDF
  con biber, porque el de `informe/` es de la versión anterior.
