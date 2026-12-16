# Plan de MD nueva — línea B (onda o calor), 2026-12-16

> **Estado: PROPUESTA.** Ninguna corrida se lanza sin autorización explícita (D-004). Cada fase
> lleva su propia declaración previa (con hash) antes de correr, y su entrada D-0xx en
> `decisions.md`. Este documento no es una declaración: fija qué se corre, para qué y en qué orden.

## 1. Qué sabemos y qué falta

**Lo que ya está medido** (sin MD nueva; 7 corridas `ondas_N79_profunda_*_zfull`, losa 80×80×40, T = 0):
- **La onda existe.** Rayleigh en [110] en 7 de 7 corridas y en [100] en 5 de 7, a la velocidad
  de la red (K1, D-018). Además los frentes L y T y el eco del fondo, visibles en las animaciones.
- **No vemos conversión de onda en calor.** El reparto entre frecuencias no se mueve en ~15 τ
  (K2, D-019, NO CONCLUYENTE por la regla). La fracción de alta frecuencia la fija el contacto:
  f_hi = 0.0001 a v = 0.55 y 0.10 a v = 2.66; equipartición = 0.5.

**Por qué con esos datos no se puede cerrar** (cada fase ataca uno de estos límites):

| Límite | Consecuencia | Fase que lo ataca |
|---|---|---|
| L1. La fuente (el contacto) cambia con v | b′ indeterminado (D-009); f_hi mezcla fuente y conversión | **F1**: onda sin bola, amplitud controlada |
| L2. Ventana de ~15 τ (bordes libres a 13.5 τ, fondo a 14.2 τ) | Una conversión lenta no se ve; la cota τ_eq ≳ 700 τ es una extrapolación | **F1** (caja periódica, sin bordes); **F2** (esponja, ventana ~100 τ) |
| L3. Losa a T = 0 | El acoplamiento anarmónico es mínimo; «coherente» en el sentido de la literatura (promedio sobre réplicas) no se puede definir | **F1b**, **F3** |
| L4. Una sola orientación (la canónica, la más elástica) | No sabemos si f_hi depende de la orientación como α_surf | **F2b** |

## 2. Fases

### F0 — Preparación (sin MD de producción, ~1 día de trabajo + ~3 h de CPU)

1. **Amplitudes reales de la onda** (sin MD). Se miden en los dumps existentes (`kw_capas.npz`):
   la amplitud de v_z y de la deformación (k·u) de la cresta de Rayleigh a r = 15–30 σ, en
   h10 … h140. Esto fija **A_imp**, el rango de amplitudes que produce un impacto real. F1 se
   ancla en él.
2. **Viabilidad de F3** (sin MD). Se suma ruido gaussiano de temperatura T a los campos de T = 0
   y se calcula la relación señal/ruido del exceso incoherente por anillo con R réplicas. De aquí
   salen T y R.
3. **Código**, todo con `revisor-lammps` antes de correr:
   - `lammps/in.paquete_onda` (nuevo): losa periódica en x e y, fondo con 5 capas fijas y sin bola.
     El estado inicial es un modo de la losa: desplazamiento y velocidad del autovector, generados
     con la base de `scripts/analizar_energia_modos.py`, que es la misma que mide K2.
   - **Arranque corto** en `in.bounce_cluster`: la bola parte a ~3 σ de la superficie con la
     velocidad de impacto ya puesta. Ahorra la caída, que en h140 es el ~80 % de los pasos.
   - **Esponja de fondo**: una capa amortiguada sobre las capas fijas. La esponja actual es
     solo lateral (anillos cilíndricos con `fix viscous`) y no se usa desde el bug de `units`
     de julio.
   - **Etapa NVT** con la bola sujeta, para termalizar la losa antes del impacto. Hoy
     `T_surf` solo hace `velocity create`, sin equilibrar.
4. **Tres corridas de validación** (~3 h):
   - V1, arranque corto contra la corrida existente h79.03: bounce.dat debe coincidir hasta
     t_c + 5 τ.
   - V2, esponja con h10 hasta 60 τ: la energía que vuelve a la región interior tras tocar la
     esponja debe ser < 5 %.
   - V3, paquete de amplitud mínima: más del 98 % de la energía sigue en el modo inicial a los
     100 τ, como en K2a.

### F1 — Onda de amplitud controlada, sin bola (prioridad 1; ~8 h de CPU)

**Idea.** Se lanza una onda de Rayleigh plana de amplitud A en una caja periódica. No hay
contacto ni bordes, así que L1 y L2 desaparecen. Se mide cuánto tarda la energía del modo en
repartirse en otros modos, τ(A). Es la prueba de Schelling (2002) adaptada a la superficie.

- **Sistema:** 24 × 24 × 40 celdas (≈ 37 × 37 × 62 σ; 92 160 átomos), periódica en x e y.
- **Modos:** Rayleigh en [100] y en [110] (k en la diagonal de la caja cuadrada), con
  k ≈ 0.3–0.5 σ⁻¹, que es la banda dominante en K1.
- **Amplitudes:** 4 por dirección: A_imp(h17), A_imp(h140), 3 × A_imp(h140) y 10 × A_imp(h140).
  Las dos altas sirven para que τ sea medible en la ventana y se pueda extrapolar hacia abajo.
- **Duración:** 500 τ (100 000 pasos), contra los 15 τ de hoy. Se añade una semilla de ruido
  de 1e-5 para que una inestabilidad paramétrica no dependa del redondeo.
- **Corridas:** 8, más 2 controles:
  - tamaño de caja 36 × 36, porque una caja chica restringe los canales de decaimiento;
  - amplitud mínima (V3) como suelo armónico.
  Van 4 en paralelo, ~2.5 h cada tanda, 3 tandas. Disco ~1 GB por corrida.
- **Predicciones:**
  - **H1:** Γ = 1/τ crece con A. Con decaimiento de tres fonones, Γ ∝ A².
  - **H0:** Γ no depende de A, o es nulo en 500 τ.
- **Lo que decide:**
  - Si τ(A_imp) ≫ 10³ τ, la conversión existe pero es irrelevante en la escala del rebote. La
    línea B se cierra: «el calor del sustrato es el que inyecta el contacto». F2 y F3 pasan a
    ser opcionales.
  - Si τ(A_imp) ≲ 100 τ, la conversión tiene que verse en la ventana de F2, así que se corre F2.
- **F1b (opcional, ~6 h):** la mejor amplitud de F1 a T = 0.05, con 3 réplicas. Mide si la
  temperatura acorta τ, que es el escenario realista de L3.

### F2 — Impacto con esponja: ventana de ~100 τ (prioridad 2; ~15 h de CPU)

**Idea.** Es el mismo impacto de las corridas actuales, pero la esponja lateral y de fondo se
come el frente saliente. Lo que queda cerca del contacto es la candidata a «estela térmica»:
fonones de alta frecuencia con velocidad de grupo baja, que no se van.

- **Sistema:** losa 80 × 80 × 40 (1.04 M átomos), arranque corto, 100 τ después del contacto.
  Son ~2.5 h por corrida con 4 procesos, medido con h140 (2.67 M pasos-átomo/s).
- **Corridas:** h17, h79.03 y h140, con la orientación canónica. Más V2 (h10), que ya está en F0.
- **Medidas:**
  - E_núcleo(t), la energía en semiesferas r < 10 σ y r < 20 σ;
  - su espectro, con el proyector de K2 sobre la región interior;
  - la forma de la cola: balística (se va), difusiva (∝ t^(−3/2)) o localizada.
- **Predicciones:**
  - **H1:** queda una componente lenta cuyo espectro se acerca a la equipartición
    (f_hi → 0.5), y más rápido con v.
  - **H0:** el núcleo se vacía al ritmo de la propagación y el espectro que queda no cambia.
- **Disco:** solo la región interior (r < 30 σ, 40 σ de arriba) cada 0.5 τ, ~2–3 GB por corrida.
- **F2b (L4, +2 corridas, ~5 h):** h79.03 con las orientaciones O20 y O09 de D-017. Predicción:
  f_hi en t_c + 1 τ sigue el orden de la fracción del espectro de la fuerza sobre c_L/a
  (canónica 94 %, O11 68 %, O09 47 %, O20 22 %). Basta con ~10 τ después del contacto, así que
  esta parte no necesita la esponja.

### F3 — Losa a T > 0 con réplicas (prioridad 3, condicional; ~21 h de CPU)

**Idea.** Es la definición estándar de la literatura. Lo coherente es ⟨u⟩ promediado sobre
réplicas con distinto estado térmico inicial. Lo incoherente es la fluctuación, y el calor del
impacto es el exceso de energía incoherente sobre la línea base térmica.

- **Sistema:** losa 80 × 80 × 40, NVT de 30 τ con la bola sujeta, NVE de 10 τ y arranque
  corto, más 20 τ después del contacto.
- **Corridas:** T = 0.05 (≈ 6 K en argón; se ajusta con F0.2), con h17 y h79.03, 8 réplicas cada
  una: 16 corridas de ~1.3 h. El equilibrado se comparte: un restart por T y réplicas por
  semilla de Langevin. Disco ~1 GB por corrida (4 capas de arriba y el corte en y).
- **Medidas:**
  - por anillo y capa: la energía coherente |⟨v⟩|², con la corrección R/(R − 1), y el exceso
    incoherente;
  - la regla de H1: el exceso incoherente crece detrás del frente, y más rápido con v.
- **Cuándo correrla:** solo si F1 deja τ(A_imp) en la ventana o ambigua, o si Gonzalo quiere la
  definición estándar en el artículo.

## 3. Resumen de costo

| Fase | Corridas | CPU (4 cores) | Disco | Depende de |
|---|---|---|---|---|
| F0 | 3 validaciones | ~3 h | ~5 GB | — |
| F1 | 10 | ~8 h | ~10 GB | F0 |
| F1b | 3 | ~6 h | ~3 GB | F1 |
| F2 + F2b | 3 + 2 | ~15 h | ~15 GB | F0 y el resultado de F1 |
| F3 | 16 | ~21 h | ~16 GB | F1 o F2 ambiguos |
| **Total máximo** | 34 | **~53 h** | **~50 GB** | (hay 262 GB libres) |

El camino corto es F0 + F1, ~11 h de CPU, y puede bastar para responder.

## 4. Qué tiene que decidir Gonzalo

1. **La pregunta exacta.** El plan prueba la hipótesis «la onda se convierte en calor» (F1, F2),
   no solo «cuánto calor deja el contacto» (eso ya lo dice K2). ¿Es esa la que le interesa?
2. **Si T > 0 entra** (F1b, F3) y a qué temperatura. Un sólido de argón «real» está a
   T* ≈ 0.3, pero ahí el ruido tapa la señal salvo cerca del contacto. F0.2 lo cuantifica.
3. **Si F3 se corre** aunque F1 sea concluyente, para tener la definición estándar.

## 5. Lo que no cambia

- La línea A (partición, `borrador_v4.tex`) no depende de esto.
- Las 7 corridas `ondas_N79_profunda_*_zfull` se conservan: son la referencia de V1.
