# Entradas de DEEPSOIL (v6.1)

Datos para rehacer el modelo del perfil de Neiva. Cada línea de `perfil_deepsoil.txt`
es: nombre de la capa, espesor (m), peso unitario (kN/m3) y Vs (m/s).

- `perfil_deepsoil.txt`: 15 capas de arena (1 m), 6 de arcilla (2.5 m) y la capa
  de roca. La roca lleva espesor 1 m: con espesor 0 DEEPSOIL falla en el paso 2b.
- `curva_E1_arena.txt`: G/Gmax y amortiguamiento (%) de la arena, columnas
  deformación (%), G/Gmax y D (%). Salen de la Tabla 10 del informe.
- `curva_E2_arcilla_zhang.txt`: lo mismo para la arcilla (Zhang, Holoceno, Tabla 13).

Ajustes del análisis (informe, Tabla 18): lineal equivalente en el dominio de la
frecuencia, nivel freático en superficie, 15 iteraciones, deformación efectiva 0.65,
amortiguamiento independiente de la frecuencia, sin presión de poros. Semiespacio de
roca con Vs = 1000 m/s, peso unitario 22 kN/m3 y amortiguamiento 1 %.

Registros (en `../../sismos/`) y factores de escala: Iwate NS (RSN 5618) 0.709,
Northridge VAS000 (RSN 1091) 1.4602 e Iquique GO01 HNN 1.0 (sin escalar).
Se guardan en DEEPSOIL como movimientos con esos nombres.
