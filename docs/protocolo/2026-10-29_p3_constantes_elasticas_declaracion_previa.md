# Declaración previa — P3: constantes elásticas y velocidades de onda del cristal LJ

**Escrita:** 2026-10-29 01:16 -03, ANTES de calcular ninguna constante.
**Origen:** filas 8 y 9 de `docs/auditoria/2026-10-15_matriz_resultados.md` (onda de Rayleigh
no demostrada; c_L = 8.28 σ/τ sin derivación) y primer paso del surrogate lineal (Lamb).

## Qué se calcula (estático, sin MD)
Cristal FCC de la simulación: a₀ = 1.5496 σ, LJ completo con rc = 2.5 σ y energía
desplazada (`pair_modify shift yes`), T = 0, masa 1 (ρ = 4/a₀³).
1. Presión del cristal ideal P(a₀) y parámetro de red de presión nula a₀* del mismo
   potencial truncado.
2. C11, C12, C44 por segunda derivada de la energía de deformación (diferencias finitas,
   δ = 1e-4; sin cruces de capas de vecinos en ese rango).
3. Velocidades: c_L = √(C11/ρ) y c_T = √(C44/ρ) a lo largo de [100]; **c_R** para la
   superficie (001), propagación [100], resolviendo la condición de borde libre del
   semiespacio cúbico (raíz numérica, no fórmula isotrópica).

## Reglas (fijadas antes)
- Si |P| > 2 % de C44 en a₀, se reporta con el término de tensión inicial y se informa
  también el resultado en a₀*. Si no, se ignora la tensión inicial y se dice.
- Comparación con las velocidades medidas, **sin ajustar nada**: 4.76 σ/τ (`ondas_N79_libre`,
  losa de 4.65σ), 5.66 / 5.83 / 6.04 σ/τ (frente de energía, losa profunda, 3 alturas) y
  5.7–6.2 σ/τ (7 alturas).
  - |c_medida − c_R|/c_R < 10 % → «compatible con Rayleigh».
  - c_R < c_medida ≤ c_T → «más rápida que Rayleigh, por debajo de la onda transversal».
  - c_medida > c_T → «no es una onda superficial; compatible con ondas de volumen».
  - Por debajo de c_R·0.9 → «más lenta que Rayleigh».
- 8.28 σ/τ se contrasta con c_L calculada: igual dentro del 3 % → «verificado»; si no,
  «no verificado».
- Esto compara la velocidad de un **frente de energía por umbral** con una velocidad de
  fase de onda lineal: la coincidencia sería consistente con Rayleigh pero **no la
  demuestra** (la polarización ρ_a y la placa de 4.65σ ≪ λ siguen abiertas).

## Lo que no decide
- No dice si hay anarmonicidad ni termalización. Es solo la línea base lineal.
- La losa real tiene superficie relajada y espesor finito; el semiespacio ideal es una
  aproximación declarada.
