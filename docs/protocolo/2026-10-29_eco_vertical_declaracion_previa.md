# Declaración previa — comprobación del eco vertical y su efecto sobre b

**Escrita:** 2026-10-29 01:21 -03, ANTES de calcular nada con el código nuevo.
**Origen:** D-010 (P3): con c_L = 9.534 σ/τ el eco vertical vuelve a 12.0 τ, no a 13.85 τ
(que suponía c_L = 8.28, no verificado).

## Transparencia sobre lo ya visto
Se conocen los tiempos de eco teóricos (12.0–12.9 τ con 9.534; 13.85–14.9 τ con 8.28) y que
el anillo más lejano llega a edad ≤ 6 τ hasta t ≈ 14.5 τ. **No** se ha mirado cuántos
puntos de ajuste caen después, ni cómo cambia b al quitarlos.

## Parte A — velocidad vertical medida del pulso (independiente de 8.28 y de 9.534)
Datos: `fig_eco_fondo.npz` de las 7 corridas (KE media por plano z, r < rcut del script
de producción). Para los planos a profundidad d ∈ [10, 45] σ bajo la superficie se toma el
tiempo del máximo de KE restringido a t < 0.95·(2D − d)/9.534, con D = 57.34 σ (antes de
que pueda volver cualquier eco a esa profundidad, aun con la velocidad más alta). Ajuste
lineal t_pico = t₀ + d/c; la incertidumbre de c es la del ajuste. Se reporta c por corrida.
- |c − 9.534| < 2σ_c y dentro del 5 % → «consistente con c_L[100] calculada».
- |c − 8.28| < 2σ_c y dentro del 5 % → «apoya 8.28».
- Otro caso → «ni una ni otra»; el pico de un pulso no lineal puede viajar más rápido que
  la fase lineal, y se mira si c crece con v.

## Parte B — ¿contamina el eco los puntos de ajuste de τ_th?
Celda de producción: primer cruce e integral, u = 0.15, ancho 10σ, variante V0, dmax 15σ,
edad 0–6 τ, sin anillos saturados (mismas funciones que P2 y la malla). Se compara:
- **A (sin corte):** producción.
- **B:** se excluyen los puntos con t − t_imp > t_eco(ρ) = √(ρ² + (2D)²)/c_L, con
  c_L = 9.534, D = 57.34 σ y ρ = R − 5 (centro del anillo: 20, 35, 45 σ).
- **C:** como B, con un margen de 1.0 τ antes (el pulso reflejado empieza antes de su pico
  y el contacto empieza antes de t_imp).
- **D:** como B, con la velocidad medida en la parte A (mediana de las 7 corridas).

Para cada corte se reajusta τ_th en las 7 alturas (bootstrap Tobit, 200 réplicas, semilla
20261029) y b en τ ∝ ε^(−b); también b′ con τ_eff. Se reporta el número de puntos
excluidos por anillo y altura.

**Regla de lectura (fijada antes):**
- Si para ambos estimadores |b_corte − b_A| < 1 σ_b(A) en B, C y D → «el eco no mueve b».
- Si en algún corte y estimador |Δb| ≥ 1 σ_b(A) → «b es sensible al eco; manda el ajuste
  con corte» y se reportan ambos.
- Si en algún corte más de 2 de las 7 alturas quedan sin τ válido (menos de 6 puntos) →
  «no evaluable con ese corte» (no se interpreta).
- Se informa siempre el cambio de significancia (b/σ), sin usarlo como criterio.

## Lo que esta prueba no cubre
- Eco lateral de los bordes de la caja (R ≈ 62 σ), medido antes (R_lateral ≈ 1).
- Ondas de cizalla y de Rayleigh reflejadas (más lentas): el corte es para el modo más rápido.
- No decide la física de τ_th; solo si una contaminación conocida mueve b.
- Sin MD nueva (D-004).
