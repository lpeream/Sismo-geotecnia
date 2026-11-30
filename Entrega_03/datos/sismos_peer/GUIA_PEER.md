# Selección de sismos en el PEER (punto 4) y paso a DEEPSOIL (punto 5)

Organizado a partir de los apuntes de clase (`recursos/Sismo Geotecnia.pdf`), con los
valores de nuestro proyecto en Neiva. Página del PEER: NGA-West2 Ground Motion Database.

## 0. Qué se busca

El enunciado pide **tres sismos: fuente cercana, intermedia y lejana**. Los escenarios
salen de la desagregación de 475 años de la Entrega 2 (Tabla 7 de ese informe):

| Escenario | Fuente (Entrega 2) | Aporte | Mw | Distancia |
|---|---|---|---|---|
| Cercana | Cortical (sistema Algeciras–Garzón, fallas del Huila) | 70 % | ≈ 6.0 | menos de 20 km |
| Intermedia | Cortical, el sismo de la desagregación | 70 % | 6.0 | ≈ 33 km |
| Lejana | Subducción intraplaca (95 km de profundidad) | 30 % | 6.9 | 110 a 130 km |

**Limitación:** el PEER no tiene sismos de subducción. Los sismos con Mw > 6.5 que trae
son de falla transformante o cortical. Nuestro sismo lejano es de subducción, así que
para la fuente lejana hay dos opciones (sección 6):
- usar un registro de Chile, que sí está filtrado;
- usar un registro de COSMOS, que hay que corregir.

## 1. Espectro objetivo (se sube como .txt de 2 columnas)

Hay dos archivos en esta carpeta. Se generan con `codigo/espectro_objetivo_peer.py`.
Los dos están **en roca**, porque el registro se aplica en la base del perfil. Es la
deconvolución: se pasa de campo libre a la base en roca.

| Archivo | Qué es | PGA | Meseta | T0 – TC |
|---|---|---|---|---|
| `espectro_objetivo_NSR10_roca.txt` | NSR-10, perfil B, Aa = Av = 0.25, Fa = Fv = 1 | 0.25 g | 0.625 g | 0.10 – 0.48 s |
| `espectro_objetivo_amenaza_E2_roca.txt` | Espectro de la amenaza (Entrega 2) | 0.196 g | 0.481 g | 0.10 – 0.28 s |

Se recomienda subir el de la **NSR-10**, como en los apuntes ("subo el de la norma"),
porque es el que rige para diseño. El de la Entrega 2 queda como comparación. Antes de
subirlo hay que verificar que lo del Excel sea lo mismo de la norma: los valores de la
tabla de arriba deben coincidir.

En el PEER:
1. Espectro objetivo → Seleccionar modelo de espectro → **Espectro definido por el usuario**.
2. Cargar el .txt.
3. Elegir la escala de la gráfica (log-log o lineal) según el nivel de detalle que se
   necesite.

## 2. Parámetros de búsqueda

| Campo | Cercana | Intermedia | Lejana (aproximación cortical) | Por qué |
|---|---|---|---|---|
| Tipo de falla | Strike slip + Reverse/Oblique | Strike slip + Reverse/Oblique | Todos los tipos | Las fallas del Huila son de rumbo dextral con componente inversa |
| Magnitud (min, max) | 5.5, 7.0 | 5.5, 7.0 | 6.5, 7.5 | Se busca por rangos alrededor de la Mw de la desagregación |
| R_JB (km) | 0, 20 | 20, 60 | — | |
| R_rup (km) | 0, 20 | 20, 60 | 80, 200 | Distancias de la desagregación |
| Vs30 (m/s) | 760, 1500 | 760, 1500 | 760, 1500 | Registros en roca (perfil B), como en la Entrega 1 |
| D5-95 (s) | vacío | vacío | vacío | Solo se llena si hay que limitar la duración |
| Pulso | Cualquier registro | NO pulso | Cualquier registro | Los registros de fuente cercana pueden traer pulso (ver Tp) |
| Número máximo de registros | 20 | 20 | 20 | El máximo es 100; en clase se usan entre 15 y 20 |
| Factor de escala inicial | 0.25, 4 | 0.25, 4 | 0.25, 4 | Se descarta lo que quede fuera de este rango |

Qué significa cada término:
- **R_JB:** distancia horizontal a la proyección de la falla en superficie.
- **R_rup:** distancia más corta al plano de ruptura.
- **Intensidad de Arias:** energía del registro.
- **D5-95:** tiempo en el que se acumula entre el 5 % y el 95 % de la energía del
  registro, es decir, la duración de la parte fuerte.

## 3. Suite (lado derecho de la página)

- **Ordenada espectral:** SRSS. Combina las dos componentes horizontales y es la mejor
  opción según la clase. Las alternativas son RotD100 (máxima, ASCE) y RotD50 (media,
  NSR-10).
- **Amortiguamiento:** 5 %.
- **Suite promedio:** aritmética.

## 4. Escalado

- **Método:** Minimizar MSE (error cuadrático medio del registro y del promedio frente
  al espectro objetivo).
- **Función de peso:** sirve para ajustar mejor el tramo de periodos que importa, que es
  el del periodo del suelo.
  - Periodo del suelo según Zeevaert (punto 3): Ts = 0.47 s con Gmax y 0.53 s
    degradado. Se toma Ts ≈ 0.5 s.
  - Puntos de periodo: 0.5·Ts, Ts y 2·Ts → **0.25, 0.5, 1.0**.
  - Pesos: entre 0.5 y 2, con el máximo en Ts → **1, 2, 1**.
- Con esto el PEER escala cada registro para que su espectro se ajuste al objetivo en el
  periodo que más nos importa.

## 5. Filtrar la lista y escoger

1. Clic en **Registros de búsqueda**.
2. Se quitan los registros que cumplan alguna de estas condiciones:
   - el factor de escala está fuera de 0.25 – 4;
   - el mecanismo no corresponde al escenario;
   - hay varias estaciones del mismo sismo (se deja una por evento).
3. De los que quedan, se escoge el de menor MSE en cada escenario: uno cercano, uno
   intermedio y uno lejano.
4. Se anota en una tabla, para justificar la elección en el informe:
   - RSN, sismo, año y estación;
   - Mw, mecanismo, R_rup y Vs30;
   - factor de escala, MSE, Tp, D5-95 e intensidad de Arias.
5. Se descargan los registros (.AT2). Las componentes H1 y H2 sirven; la vertical no.

## 6. Fuente lejana (subducción) fuera del PEER

- **Chile:** sus registros sí vienen filtrados y se pueden usar directamente.
- **COSMOS:** no filtra el ruido. El ruido cambia el contenido de frecuencias, así que
  hay que corregirlo en SeismoSignal (corrección de línea base). Después:
  1. Subir el registro a DEEPSOIL y bajar los datos espectrales.
  2. Ponerlos en la misma gráfica del espectro de la norma (Excel).
  3. Sacar la media aritmética de H1 y H2; la vertical no se tiene en cuenta.
  4. Buscar el factor de escala con el que la media se ajuste al espectro.

## 7. Pasar a DEEPSOIL

- Los .AT2 del PEER se abren directamente en DEEPSOIL. El factor de escala del PEER se
  pone en DEEPSOIL al cargar el sismo.
- Análisis: Frequency Domain → **Equivalent Linear** → Discrete Points, sin generación de
  presión de poros, Gmax a partir de **Vs**, unidades métricas.
- Perfil:
  - la frecuencia máxima de cada capa, f = Vs/(4H), debe quedar entre **20 y 60 Hz**;
  - estrato 1 (Vs = 150 m/s): capas de 1 m → f = 37.5 Hz;
  - estrato 2 (Vs = 385 m/s): capas de 2 m → f = 48 Hz.
- Curvas: arena → curva de los ensayos (punto 2). Arcilla → Zhang, Holoceno
  (Tabla 13 del informe); Darendeli como sensibilidad.
- Después de configurar: guardar, cerrar y volver a abrir el archivo antes de correr.
