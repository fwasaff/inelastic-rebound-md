# Declaración previa — conjunto de orientaciones de la bola, losa 24×24×14 (D-016)

**Escrita:** 2026-12-14, ~17:30, ANTES de lanzar y antes de escribir el análisis.
**Autorización (D-004):** pendiente; no se lanza sin un «sí» explícito de Felipe.
**Motivo:** el borrador v4 usa una trayectoria por velocidad y la incertidumbre ±0.03 de D-012
(estimada con otra losa). Falta la dispersión por orientación con la losa de referencia.

## Corridas (120)
`lammps/in.bounce_cluster`, N = 79 (`cluster_N79_min.dat`), losa (24,24,14), c_ps = 0,
dt = 0.005, T_ball = 0, t_total = 400, h0 ∈ {11.03, 18.64, 28.15, 41.47, 58.6, 79.53}.
Orientaciones: 20 rotaciones uniformes en SO(3), `lammps/clusters/orientaciones_D016.txt`
(scipy `Rotation.random(20, random_state=20261214)`, ángulos de Euler extrínsecos x→y→z =
`-var ax ay az`). Casos `O{kk}_h{h0}`. Lanzador `scripts/run_orientaciones_S24.sh`
(6 en paralelo, orden: orientación 01 en las 6 alturas, luego 02, …). Salida
`data/outputs/activo/orientaciones_S24/`. La orientación canónica (S24_h*) NO entra en el
conjunto; se usa solo como comparación.
Si a la hora del análisis no han terminado las 20, se analiza con las orientaciones completas
en las 6 alturas (mínimo 10) y se dice cuántas son.

## Controles
- **C8. Cierre:** |1 − Σα| < 1e-3 (convención de `tabla_articulo_S24.py`); se excluye la corrida
  que falle y se informa.
- **C9. Rebote:** se detecta un primer apogeo (find_peaks, prominencia 0.5); si no, se excluye.

## Análisis (fijado ahora)
Para cada altura: media, desviación estándar (sd) y SEM = sd/√n de e₁, α_CM, α_TB, α_ΔVB,
α_surf, α_ball, f_ball, N_c^ef; v = media.

- **Q1 (incertidumbre de una trayectoria):** se informa sd de cada α por altura y se compara con
  ±0.03 (α_CM, α_TB, α_ΔVB) y ±0.004 (α_surf) de D-012. Descriptivo.
- **P6 (meseta de α_TB):** ajuste lineal ponderado (pesos 1/SEM²) de ⟨α_TB⟩ contra v en las 4
  alturas 18.64–58.6 (las mismas de P5). «MESETA» si |b| < 2·se y |b|·0.79 < 0.03
  (0.79 = rango de v); «CRECE» si b > 2·se; «DECRECE» si b < −2·se; si no, «NO DETERMINADO».
  Secundario (se informa, no reemplaza): las 3 alturas 18.64–41.47 (régimen II de D-015).
- **P7 (¿es típica la orientación canónica?):** para cada altura y cada α, z = (S24 − media)/sd.
  Se informa cuántos |z| > 2 hay de 6×5 (α_CM, α_TB, α_ΔVB, α_surf, f_ball). Descriptivo.
- **P8 (N_c^ef de N=79 con barras):** ⟨N_c^ef⟩ ± SEM por altura y media del régimen II (4
  alturas); se informa junto al 24.9 ± 1.7 de D-015. No cambia el veredicto de P4.

## Qué cambia en el manuscrito
Tabla I pasa a medias ± sd sobre orientaciones; la frase de meseta se ajusta al veredicto de P6;
se quita el \pend de orientaciones.
