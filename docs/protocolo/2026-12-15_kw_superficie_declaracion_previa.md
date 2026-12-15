# Declaración previa — K1: dispersión k–ω de la superficie en las losas profundas (línea B)

**Escrita:** 2026-12-15, ANTES de escribir el código de análisis y sin haber mirado ningún
espectro k–ω de estas corridas. Post-proceso de corridas existentes: **sin MD nueva** (D-004 no
aplica). Pedido de Felipe (2026-12-15): «escribe la declaración del análisis k–ω».

**Pregunta.** ¿Qué onda lleva la energía por la superficie después del impacto: Rayleigh, una
onda de volumen rasante (T o L) u otra cosa? Cierra (o no) la objeción 8 («es Rayleigh: no
demostrado», auditoría 2026-10-15) y explica (o no) por qué el frente de energía medido
(5.66–6.18 σ/τ, crece con v; auditoría 2026-10-15 §9) va más rápido que c_R[100].

## Datos
`data/outputs/activo/ondas_N79_profunda_h{10,17,28.15,56.93,79.03,109,140}_zfull/traj.lammpstrj`.
Losa fcc 80×80×40 celdas (a₀ = 1.5496; L = 123.97 σ, periódica en x, y; espesor ≈ 62 σ),
N = 79 en orientación canónica, c_ps = 0, losa a T = 0. Dump cada 50 pasos (0.25 τ), ~88 cuadros
(≈ 22 τ) desde ~t_imp; columnas id type x y z vx vy vz ke pe. Átomos de la losa: id ≤ 1 036 840;
los 79 de la bola se excluyen.

**Regímenes que el diseño excluye o no.** Con Δk = 2π/L = 0.0507 σ⁻¹, todo k resuelto cumple
k·H ≥ 3 (H ≈ 62 σ): no hay régimen de placa (la objeción 8 venía de una placa de 4.65 σ). La red
discreta baja la frecuencia a k grande; se usa solo k ≤ 0.8 σ⁻¹ (λ ≥ 7.9 σ ≈ 5 a₀).

## Velocidades teóricas (calculadas antes; `scripts/velocidades_superficie_001.py`, valida
c_R[100] = 5.258 de D-010)
| dirección | c_L | c_T | c_R (sagital) |
|---|---|---|---|
| [100] | 9.534 | 7.194 (las dos) | 5.258 |
| [110] | 11.094 | 7.194 (SV, pol. [001]); 4.424 (SH, pol. [1-10]) | 5.876 |

## Estimador (fijado ahora)
1. **Capas.** Con las posiciones del primer cuadro, capas por z con paso a₀/2; capa 0 = la
   superior. Posición de referencia r_j = la del primer cuadro.
2. **Transformada espacial directa** (sin malla): para cada cuadro y capa,
   V_α(k, t) = Σ_j v_{α,j}(t) exp(−i k·r_j), α ∈ {x, y, z}, en los k de dos cortes:
   [100]: k = (n Δk, 0); [110]: k = (n, n) Δk; n = 1…⌊0.8/|Δk_dir|⌋.
3. **Transformada temporal:** se resta la media temporal, ventana de Hann sobre los ~88 cuadros,
   relleno con ceros ×8; potencia P_α(k, ω) = |V_α(k, ω)|². Δω nativo ≈ 0.29 τ⁻¹.
4. **Componentes:** «longitudinal en el plano» v_∥ = v·k̂, «transversal en el plano» v_⊥ y v_z.
5. **Cresta:** para cada k en [0.15, 0.8] σ⁻¹, ω_c(k) = máximo de P_z(k, ω) en ω > 0.3 τ⁻¹
   (interpolación parabólica). Ajuste ω_c = c·k por el origen (mínimos cuadrados sin peso);
   error de c por bootstrap sobre los k (2000, semilla 11).

## Controles (antes de interpretar)
- **K1a (estimador):** el mismo código sobre un campo sintético en las posiciones y tiempos
   reales: onda plana v_z = cos(k·r − c₀|k|t) con c₀ = 5.5 en [100] y [110], más ruido del 20 %.
   Debe devolver c₀ dentro del 2 %. Si no, se corrige el estimador antes de mirar datos.
- **K1b (Parseval):** Σ_k,ω P ≈ (N_capa · energía cinética temporal) dentro del 5 % para el
   conjunto completo de k (comprobación en una corrida, con k en toda la malla de la capa).
- **K1c (corte de k):** c con k ≤ 0.6 frente a k ≤ 0.8: |Δc|/c < 3 %; si no, la red discreta
   pesa y se informa el resultado con k ≤ 0.6.

## Reglas de decisión (por corrida y dirección)
**R1 (identificación de la cresta principal en [100]):** «RAYLEIGH» si se cumplen las tres:
- (a) |c/c_R − 1| < 0.10 y c está más cerca de c_R que de c_T;
- (b) **polarización elíptica:** fase del espectro cruzado V_∥·V_z* sobre la cresta (k ∈ [0.15,
   0.8]) con media en ±(90 ± 25)°;
- (c) **localización en la superficie:** a k = 0.5 σ⁻¹ (λ = 12.6 σ), la potencia de la cresta en
   la capa a profundidad ≈ λ es < 0.3 de la de la capa 0.
«VOLUMEN T» o «VOLUMEN L» si (a) se cumple con c_T o c_L en lugar de c_R; «NO IDENTIFICADA» en
otro caso. Veredicto global en [100]: el de la mayoría de las 7 corridas, y se informa cuántas.

**R2 ([110], secundaria):** lo mismo con c_R[110] = 5.876 y c_T(SV) = 7.194. Si la cresta queda
cerca de c_T(SH) = 4.424 se informa «SH» (la SH no tiene v_z en [110] exacto: si aparece en P_z,
se señala como fuga del corte).

**R3 (¿explica la anisotropía el frente rápido?):** con los veredictos de R1 y R2, se compara la
velocidad del frente de cada corrida (la recta del frente sin saturados, 5.66–6.18; auditoría §9,
`fig_coherencia_frente_estela.npz` de cada corrida)
con max(c[100], c[110]) de las crestas: «EXPLICADA» si el frente está dentro de ±5 % de la cresta
más rápida, «NO EXPLICADA» si no. Descriptivo; no se cambia la definición del frente.

**R4 (reparto por rama, secundaria):** fracción de Σ(P_∥ + P_⊥ + P_z) en k ∈ [0.15, 0.8] dentro
de los sectores ω/k ∈ [0.9 c_R, (c_R + c_T)/2) «R», [(c_R + c_T)/2, (c_T + c_L)/2) «T»,
[(c_T + c_L)/2, 1.1 c_L] «L», resto «otro»; por corrida y dirección. Ajuste lineal de f_R contra
v (7 puntos): «BAJA CON v» si b < −2·se, «SUBE» si b > 2·se, si no «SIN TENDENCIA». Es la parte
que toca a H1 (más no linealidad → más energía fuera de las ramas lineales). Se informa también
con las 5 corridas de bola sólida (v ≤ 1.67).

## Lo que esto no cubre
- No separa coherente de térmico (eso es la SED resuelta en el tiempo, K2, otra declaración).
- Una orientación (canónica) y una trayectoria por velocidad.
- ω > 12.6 τ⁻¹ no se resuelve (dump cada 0.25 τ); el análisis vive en ω ≲ 6 τ⁻¹.
- Las crestas son de la losa periódica de 124 σ: a t ≳ L/(2 c) ≈ 10–12 τ el frente se cruza con
   sus imágenes; eso no cambia la relación de dispersión, pero sí impide leer amplitudes radiales.

## Salidas
Código `scripts/analizar_kw_superficie.py`; log `resultados/superficie/kw_superficie.log`;
figura `resultados/superficie/fig_kw_superficie.png` (mapas k–ω de P_z en [100] y [110] para
v mínima y máxima, con las rectas teóricas).
