# Declaración previa — fuerza de contacto con muestreo fino (D-014)

**Escrita:** 2026-12-14, ANTES de lanzar las corridas.
**Autorizada por:** Felipe, 2026-12-14 («lanza las corridas»). MD nueva (D-004).
**Motivo:** D-013 dejó P1 no interpretable porque F(t), muestreada a 0.1 τ, tiene contenido a
ω altas que no se resuelve (C2 falló, hasta 54 %), y el signo de la pendiente de R(v) depende
de esa banda.

## Corridas
- (24,24,14) × 6 alturas (h0 = 11.03, 18.64, 28.15, 41.47, 58.6, 79.53). N = 79, c_ps = 0,
  dt = 0.005, T_ball = 0, bc_xy = p, t_total = 400. Mismo input que `S24_*`
  (`lammps/in.bounce_cluster`), con la opción nueva `ffine_t0/ffine_t1`: escribe
  `fuerza_fina.dat` **cada paso** (0.005 τ, Nyquist 628 τ⁻¹) con la fuerza **directa**
  superficie→bola (`compute group/group`, componente z) en las ventanas
  [20,34], [30,45], [40,54], [50,63], [61,74], [73,85] τ (bloque Uc > 0 de las corridas S24 ± 3 τ).
- Prueba previa (h0 = 11.03, t_total = 36): la corrida partida reproduce la normal a ~1e-13 y
  Fz directa = M dV/dt + Mg a 4e-5 de F_max. `bounce.dat` repite las líneas en los bordes de
  tramo; el análisis elimina los tiempos duplicados.
- Directorio: `data/outputs/activo/fuerza_fina/S24f_h*`. Lanzador: `scripts/run_fuerza_fina.sh`.

## Controles (antes de interpretar)
- **C4. Convergencia en el muestreo:** W_full con Fz cada paso vs. cada 2 pasos: < 2 %.
- **C5. Reproducibilidad:** α_surf de la corrida nueva vs. la `S24_*` del mismo h0: |Δ| < 0.005
  (la corrida partida reconstruye vecinos en los bordes de tramo; no se exige igualdad bit a bit).
- **C2'.** FFT vs. Parseval con la fuerza fina: < 1 %.

## Estimadores (fijados ahora)
- **W_full:** Hunter ec. 20 con Fz fina sobre todo el espectro (lo que pedía D-013).
- **W_low:** misma integral con ω ≤ c_L/a = 4.77 τ⁻¹ (a = 2 σ), banda donde vale Hunter
  (k₁a < 1).
- R_full = α_surf/(W_full/E₀) y R_low = α_surf/(W_low/E₀), con E₀ y α_surf de la propia
  corrida nueva (definición de D-013).

## Regla de decisión (P1', la de D-013 aplicada a los dos estimadores)
Ajuste log R = a + s log v en las 6 alturas; veredicto por estimador con las reglas de D-013
(LINEAL / EXCESO QUE CRECE CON v / DÉFICIT QUE CRECE CON v / NO DETERMINADO).
- Si **R_full y R_low dan el mismo veredicto**, ese es el resultado de P1.
- Si **difieren**, el resultado es «depende de la banda de frecuencias» y **no se elige** uno.
  Se reporta además qué fracción de ∫ω²|F|² hay por encima de 4.77 τ⁻¹ y por encima de la
  frecuencia máxima de fonones de la red, como dato.
- Secundario: lo mismo con la bola sólida (v ≤ 1.72, 5 alturas).

## Lo que esto no cubre
- Una corrida determinista por altura (no hay réplicas).
- No dice si la energía que entra es coherente o térmica (b′).
