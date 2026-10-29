# Registro de resultados

Un resultado = una afirmación + el script que la produce + la corrida de la que sale + su estado.
Los datos pesados viven en `data/outputs/` (no versionado); aquí solo se registra dónde.
Estados según `docs/auditoria/2026-10-15_matriz_resultados.md`. Actualizar al cerrar cada análisis.

## Línea A — canales de energía (manuscrito RBEF)

| # | Resultado | Script | Datos | Estado |
|---|---|---|---|---|
| A1 | La energía se cierra: Σα = 1 en las 210 corridas | `analizar_orient.py` | `data/outputs/terminado/cluster_orient/` | CONFIRMADO (árbitro y verificador, ronda 3) |
| A2 | Tabla I: partición promediada sobre 5 orientaciones, N=79 | `analizar_orient.py` | `terminado/cluster_orient/tabla_orient.txt` | CONFIRMADO |
| A3 | Tabla II: f_ball = (3N−3)/(3N−3+3·N_c^ef), N_c^ef = 24.2 ± 7.7 (ventana 1.1<v<1.8, 15 corridas por N) | `analizar_orient.py`, `fig_Nc_escalas.py` | `terminado/cluster_orient/`; `resultados/energia_canales/tabla_orient.txt` | CONFIRMADO con la ventana declarada. Es un parámetro ajustado; una constante estricta no describe los datos dentro del error estándar (χ² ≈ 50) y deriva con v |
| A4 | Tres escalas de N_c: ef ≈ 24, geom ≈ 43–93, part ≈ 284–414 | `medir_Nc.py` | `terminado/Nc_runs/Nc_medido.npy` | CONFIRMADO con la definición corregida: N_c^part es un promedio en ventana (KE>5 % del pico); en la compresión máxima vale 87–381 |
| A5 | Bola sólida hasta v≈1.7, fundida en v≈2 | `medir_fusion.py`, `medir_fusion_bola.py` | `terminado/Nc_runs/`, `activo/medir_fusion_bola.log` | PROVISIONAL: g(r) solo a v=1.44 y 2.02; la frontera medida está entre 1.67 y 1.99 |
| A6 | Sesgo de tamaño de losa ≈ 0.06 E₀ | `run_slab_test.sh` | `terminado/slab_test/` | PROVISIONAL: una orientación y una v; el cambio queda dentro de la dispersión entre orientaciones. Sensibilidad: N_c^ef 24±8 → 41±12 |
| A7 | h₁/h* ≈ 0.96 (primer rebote) | `fig_largo.py` | `terminado/cluster_N79_long/` (orientación o0) | REFORMULADO en v3: es coincidencia de o0; con 5 orientaciones α_cm/α_TB = 1.8 (0.6–4.6) |
| A8 | Adhesión (c_ps=1): ninguna bola rebota, h₀* ∝ N^0.73 | `fig_adhesion.py` | `terminado/adhesion_N*` | CONFIRMADO como número; el script no regenera la figura (ruta) |

Pendientes de esta línea: ver `docs/manuscritos/rbef/arbitraje/` y los informes de la ronda 3 (2026-10-28).

## Línea B — superficie: onda o calor (H1 de Gonzalo)

| # | Resultado | Script | Datos | Estado |
|---|---|---|---|---|
| B1 | Las corridas profundas conservan la energía (≈0.1 ε) | auditoría §6.2 | `activo/ondas_N79_profunda_*` | CONFIRMADO |
| B2 | τ_th(v) en 7 velocidades: 2.43 → 1.18 τ | `ajustar_tau_th_7v.py` | `activo/ajuste_tau_th_7v.log` | CONFIRMADO como número |
| B3 | b = 0.275 ± 0.037 en τ = A·ε^(−b), primer cruce | `ajustar_tau_th_7v.py` | idem | CONFIRMADO como número; interpretación abierta |
| B4 | b ≈ 0.30 ± 0.10 con ξ integral y bloques (≈3 σ) | `ajustar_tau_th_7v_int.py`, `_bloques.py` | `activo/ajuste_tau_th_7v_{int,bloques}.log` | PROVISIONAL: σ_b probablemente optimista |
| B5 | Con bola sólida (v ≤ 1.67) el integral da 1–2 σ | `ajustar_tau_th_7v_bloques.py` | `activo/ajuste_tau_th_7v_bloques_solido.log` | EXPLORATORIO |
| B6 | b > 0 es firma de anarmonicidad (H1) | `auxiliar_p1_escala_fuente.py`, `auxiliar_p1_malla_b_prima.py` | `docs/auditoria/2026-10-15_p1_escala_fuente.md`, `resultados/superficie/malla_b_prima.log` | NO SOSTENIDO: la fuente explica buena parte de b. b′ queda **no determinado** (rango −0.05…+0.16, 2/60 celdas con z ≥ 3) |
| B7 | ξ es una longitud de coherencia | `auxiliar_p2_*` | `docs/auditoria/2026-10-15_p2_*.md` | NO VALIDADO: confunde escala con fracción coherente |
| B8 | El frente de energía es balístico, c = 5.7–6.2 σ/τ | `medir_coherencia_frente_estela.py` | `activo/coherencia_frente_estela_0953.log` | CONFIRMADO (definido por umbral) |
| B9 | Es una onda de Rayleigh | `medir_polarizacion_frente.py` | `activo/` | NO DEMOSTRADO: placa de 4.65σ ≪ λ |
| B10 | La superficie termaliza | — | — | NO DEMOSTRADO: sin observable de equipartición |

Figuras de esta línea: `superficie/figuras/` (copias versionadas; los originales y los `.npz` están en `data/outputs/activo/`).
Protocolo y declaraciones previas: `docs/protocolo/`.
