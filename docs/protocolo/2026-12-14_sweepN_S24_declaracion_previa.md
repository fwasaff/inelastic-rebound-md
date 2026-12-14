# Declaración previa — sweep N y dumps de la bola con la losa 24×24×14 (D-015)

**Escrita:** 2026-12-14, ~14:00, ANTES de lanzar las corridas y antes de escribir el análisis.
**Autorizada por:** Felipe, 2026-12-14 («lanza el sweep N y los dumps»). MD nueva (D-004).
**Motivo:** el borrador v4 (§III.E y régimen III) usa N_c^ef(N) y la estructura de la bola
(B.4) medidos con losas que subestiman α_surf (8×8×6) o distintas de la de referencia.

## Corridas (24 en total)
Comunes: `lammps/in.bounce_cluster`, losa (24,24,14), c_ps = 0, dt = 0.005, T_ball = 0,
bc_xy = p, t_total = 400, h0 ∈ {11.03, 18.64, 28.15, 41.47, 58.6, 79.53} (las mismas del sweep
antiguo y de `S24_*`). Lanzador: `scripts/run_sweepN_S24.sh`. Salida:
`data/outputs/activo/sweepN_S24/`.

- **A. Sweep N (18):** N ∈ {13, 55, 87} (`lammps/clusters/cluster_N{13,55,87}_min.dat`) ×
  6 alturas. Casos `N{N}_h{h0}`. N = 79 no se repite: se usa `recalculo_superficie/S24_h*`.
- **B. Dumps de la bola (6):** N = 79 × 6 alturas, con `dump_freq = 50` (cada 0.25 τ) y
  `z_dump_bot = 25` (sobre la superficie, que termina en z = 14·a₀ = 21.69 σ: ningún átomo de
  superficie, solo se vuelca la bola). Casos `D79_h{h0}`.

## Controles (antes de interpretar)
- **C6. Cierre:** |1 − (α_CM + α_TB + α_ΔVB + α_lat + α_surf)| < 1e-3 en las 24 corridas.
- **C7. El dump no altera la dinámica:** las corridas `D79_h*` reproducen `bounce.dat` de
  `S24_h*` (mismo h0): max |ΔZcm| < 1e-6 σ y |Δα_surf| < 1e-4.
Si C6 falla en una corrida, esa corrida se excluye y se informa. Si C7 falla, la parte B no
se usa.

## Parte A — análisis (fijado ahora)
Partición en el primer apogeo con la misma convención de `scripts/tabla_articulo_S24.py`.
Régimen II = las 4 alturas con 0.9 < v < 1.75 (h0 = 18.64, 28.15, 41.47, 58.6).

Para cada N: N_c^ef(N) = media sobre las 4 alturas del régimen II de
(3N − 3)(1 − f_ball)/(3 f_ball), con f_ball = α_ball/(α_ball + α_surf); error = desviación
estándar de las 4 / √4.

**P4 (forma de N_c^ef en N):** ajuste ponderado log N_c^ef = a + β log N con
N ∈ {13, 55, 79, 87}.
- «CONSTANTE» si |β| < 2·se y |β| < 0.2.
- «CRECE CON N» si β > 2·se; «DECRECE CON N» si β < −2·se.
- Si no, «NO DETERMINADO».
Secundario (se reporta, no reemplaza): el mismo ajuste sin N = 13.
Si el principal y el secundario difieren, se informan los dos y no se elige.

**P5 (meseta de α_TB por N):** para cada N, «meseta» si el rango (máx − mín) de α_TB en las 4
alturas del régimen II es < 0.06 (dos veces la incertidumbre de una trayectoria, ±0.03, D-012).
Descriptivo; no hay umbral sobre cuántos N deben cumplirlo.

Contexto (sin regla): comparar α_TB y α_surf de cada N con el sweep antiguo de la losa 8×8×6
(`data/outputs/terminado/cluster_N*`).

## Parte B — análisis (fijado ahora)
Mismo observable que B.4 (`scripts/medir_fusion_bola.py`): S(t) = fracción de los enlaces
iniciales de la bola (r < 1.35 σ) que sobrevive; T_eff = 2 T_B/(3N − 3). Por altura se
reporta S medio (t > fin del contacto + 2 τ, hasta el segundo contacto), S en el primer
apogeo, T_eff máx y T_eff en el primer apogeo.

**Criterio de «bola sólida» (el mismo que B.4, declarado el 2026-10-12):** T_eff máx < 0.30
y S medio ≥ 0.88. El régimen III del borrador se define con las alturas que NO cumplen el
criterio. No se ajusta ningún umbral nuevo.

## Qué cambia en el manuscrito según el resultado
- P4 «CONSTANTE»: §III.E puede afirmar N_c^ef ≈ constante con la losa de referencia.
- Cualquier otro veredicto: §III.E describe N_c^ef(N) sin la afirmación de constancia.
- Parte B: reemplaza [B4] en el régimen III.

## Corrección antes de lanzar (~14:05, sin datos)
La versión hasheada a las 13:59 (sha256 `8898c6a4…`) decía `z_dump_bot = 1000`. LAMMPS lo
rechaza (la región debe quedar dentro de la caja). Se cambió a 25 σ tras una prueba de
arranque (0.5 τ, losa 24×24×14): `dump_atoms` = 79 átomos, solo la bola. No cambia ningún
análisis ni criterio.
