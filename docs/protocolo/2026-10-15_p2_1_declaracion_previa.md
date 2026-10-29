# P2.1 — Declaración previa del nulo de dilución (escrita ANTES de calcular)

**Fecha y hora:** 2026-10-15, entre 20:16 y 20:17 −03 (acotada por las marcas de tiempo de `decisions.md`, 20:16:02, y de `scripts/auxiliar_p2_1_extraer_capa.py`, 20:17:08; la primera versión decía «20:25» por error). Antes de crear los scripts de P2.1 y antes de
cualquier cálculo nuevo. Se registrará como D-009 con la autorización del
investigador; no se toca `decisions.md` durante P2.1.

**Lo ya visto (no ciego):**
- P2 completo, incluida la tabla [3] de `analisis_real.log`: ξ₁, ξ_int, f_mean,
  f_axi y KE del anillo frente a la edad en h10, h28.15 y h140.
- La respuesta a O1: C tardío ≈ −0.3/−0.4 en d ≈ 2σ.
- La corrida rápida **del revisor** del nulo de dilución, que no he reproducido ni
  validado: ξ₁ medido cae más despacio que la mezcla en 6 de 7 corridas. Que ese
  resultado se conozca es un riesgo de sesgo. Por eso el criterio de abajo se fija
  ahora, y el procedimiento se valida primero en campos sintéticos.

## 1. Notación

En un anillo A, en el instante t, con velocidades V_i en la base local:
- P(t) = ⟨|V_i|²⟩_A (potencia por átomo);
- K(d, t) = ⟨V_i·V_j⟩_{pares a distancia d}, una cantidad **aditiva**: si V = S + N con
  S y N independientes, entonces K_V = K_S + K_N + (términos cruzados de media cero);
- C_amp(d, t) = Σ V_i·V_j / Σ |V_i||V_j| (producción), que **no** es aditiva;
- ξ₁ = primer cruce de 1/e de C_amp (producción).

## 2. Mecanismos, separados

| Código | Mecanismo | Qué es constante | Qué cambia | Predicción para ξ₁ | Predicción para la forma de K |
|---|---|---|---|---|---|
| **A** | Dilución de **amplitud** pura: V = a(t)·S | La forma espacial de S; no hay otra componente | a(t) | **ξ₁ constante, exactamente** (C_amp es homogénea de grado 0 en V) | K/P constante |
| **A2** | Superposición de componentes de **la misma escala** con fases relativas distintas | El espectro espacial | La fase relativa | ξ₁ constante (en la esperanza) | K/P constante |
| **E** | Pérdida **temporal** de fase con espectro espacial fijo: V(t) = cos θ(t)·S₁ + sin θ(t)·S₂ | El espectro espacial y la potencia | La correlación temporal ⟨V(t)·V(0)⟩ → 0 | **ξ₁ constante**: ξ₁ es ciego a esta decoherencia | K/P constante |
| **B** | Dilución **relativa**: V = a(t)·S + N, con N incoherente de estadística fija (blanca, o **estructurada** como la MD tardía: B′) | Las formas de S y de N y la potencia de N | La fracción coherente f_c(t) | ξ₁ cae al bajar f_c; con N blanco va hacia el piso; con N estructurado, hacia el ξ₁ de N | K(d, t) ∈ cono{K_S, K_N}: dos formas fijas |
| **C** | Cambio **real de escala**: S_ℓ(t), con ℓ que baja de 3 a 1 a potencia fija | La potencia | ℓ | ξ₁ cae ∝ ℓ | K/P cambia de forma de manera **continua** y sale del cono de dos formas de los extremos |
| **D** | **Salida** del campo coherente del anillo sin perder coherencia: S modulado por una envolvente radial que lo atraviesa, + N fijo | La coherencia global de S | La ocupación radial del anillo | ξ₁ cae. En los fotogramas de ocupación parcial, la forma de K restringida al anillo se **acorta** (efecto ventana) | Sale del cono solo mientras la ocupación es parcial |

**Nulo mínimo necesario:** B. Es el único que predice la caída de ξ₁ sin ningún cambio
de escala ni de fase. A, A2 y E predicen ξ₁ constante y sirven como controles: si en la
MD ξ₁ cae, A y E solos no la explican. **C y D son las alternativas.**

**Lo que no se puede distinguir solo con ξ₁:** B, C y D predicen una caída. Hacen falta
la forma de K y la ocupación radial. **E es invisible para ξ₁** en cualquier caso.

## 3. Prueba operativa del nulo B en la MD (subrogado de mezcla)

Para cada corrida y anillo fijo de 10σ (principal: [15, 25]; el resto, si hay
ventana), con la edad, los frames y la exclusión de saturados de producción:
- k_pk = el frame de máxima P(t), con edad en [−1, 6];
- L = los frames con edad ≥ 4 (campo tardío);
- transición = los frames estrictamente entre k_pk y el primer frame de L.

**Subrogado.** Para cada frame t de la transición y cada elección (k ∈ {k_pk − 1, k_pk,
k_pk + 1}, l ∈ L):
- w = (P(t) − P_l)/(P_k − P_l), recortado a [0, 1];
- V_sur = √w·V_k + √(1 − w)·V_l, con los **mismos átomos** (por id) y las posiciones del
  frame t;
- ξ₁_sur = ξ₁ de producción sobre V_sur.

**Envolvente:** el rango [mín, máx] de ξ₁_sur sobre todas las elecciones (k, l).
Δ(t) = ξ₁_med(t) − mediana(ξ₁_sur).

**Clasificación por corrida** (sobre los frames de transición en los que ξ₁_med y la
envolvente no están **ambos** en el piso 1.125):
- «dentro» si ≥ 70 % caen dentro de la envolvente;
- «más rápido» si la mayoría cae por debajo;
- «más lento» si la mayoría cae por encima;
- «mixto» en otro caso.

**Regla global (7 corridas):**
- ≥ 5 «dentro» ⇒ «B basta para ξ₁; ξ₁ no requiere pérdida de coherencia». **No**
  demuestra el mecanismo.
- ≥ 5 «más rápido» ⇒ B es insuficiente: hay pérdida adicional de correlación (C, D u otro).
- ≥ 5 «más lento» ⇒ B sobrepredice la caída: la forma coherente se ensancha o el
  residuo se construye progresivamente (B no estacionario).
- Cualquier otro caso ⇒ **no identificable** con ξ₁.

**Diagnósticos complementarios (descriptivos, no entran en la regla):**
1. Residuo del cono: R(t) = min_{α,β ≥ 0} ‖K(·, t) − α·K_pk − β·K̄_L‖² / ‖K(·, t)‖² sobre
   los bins válidos (NNLS). Su nivel de ruido es el R de los frames de L frente a K̄_L.
2. Ocupación radial dentro del anillo: w_eff(t) = (Σ_r P_r)²/Σ_r P_r² × 1σ, con anillos
   de 1σ. D predice R > ruido solo cuando w_eff < 10σ.
3. Reparto de la KE por componente (v_ρ, v_φ, v_z) frente a la edad (objeción O8 de P2).

## 4. Validación previa en campos sintéticos (compuerta)

Se usan las posiciones de la capa superior de P2 y el anillo [15, 25], con 40 frames
cada 0.25 τ y 20 realizaciones por caso (semillas fijas). Los campos se generan con
una implementación independiente (suma de ondas planas, como en P2) y **no se ajustan
a ninguna curva de la MD**.

| Caso | Construcción | Predicción de la clasificación del subrogado |
|---|---|---|
| A | a(t) = e^(−t/1.5)·S (ℓ = 3) | ξ₁ constante; subrogado «dentro» |
| A2 | S₁ + S₂ (ℓ = 3, independientes), con pesos que rotan | ξ₁ constante |
| E | cos θ(t)·S₁ + sin θ(t)·S₂, θ: 0 → π/2 | ξ₁ constante; la correlación temporal ⟨V(t)·V(0)⟩/P cae de 1 a 0 (calculada aparte) |
| B | a(t)·S + N blanco fresco por frame; f_c(t) sigmoide de 0.9 a 0.05 | «dentro» |
| B′ | a(t)·S + N estructurado fresco por frame (ondas isótropas λ = 4: J0 negativo a ~2σ, como la MD tardía) | «dentro» |
| C | S con ℓ(t) de 3 a 1 (las mismas fases, k escalado), potencia fija, + 10 % de ruido blanco | «más rápido» |
| D | S (ℓ = 3, congelado) × envolvente radial gaussiana (σ_r = 4σ) que atraviesa el anillo a 6σ/τ, + N blanco fijo (10 % de la potencia pico) | **Desconocido**: es lo que se mide |

**Compuerta para aplicar el subrogado a la MD:** B y B′ deben dar «dentro» en ≥ 70 %
de las realizaciones, y C debe dar «más rápido» en ≥ 70 %. Si no se cumple, el
contraste con la MD **no se hace** (o se reporta solo como descriptivo) y se informa
de que el método no discrimina.

D: si D da «dentro», el subrogado **no** distingue la salida del pulso de la dilución;
si da «más rápido», no distingue la salida de un cambio de escala salvo con la
ocupación radial.

## 5. Qué refutaría cada explicación en la MD

- **B (como explicación suficiente de ξ₁):** «más rápido» o «más lento» en ≥ 5/7, o
  R(t) por encima de 3 veces el ruido con ocupación completa en la mayoría.
- **C:** que R(t) ≈ ruido durante toda la transición (la forma cabe en dos extremos).
- **D:** que R(t) > ruido con ocupación completa (w_eff ≈ 10σ).
- **A/E solos:** que ξ₁ caiga, lo que ya se observa en producción.

## 6. Datos

Una relectura nueva de las 7 trayectorias guarda la capa superior completa (id, x, y,
v) de los frames de la ventana, en float32: ~20 MB por corrida, en
`data/outputs/activo/p2_1_dilucion/`. Así no hacen falta más relecturas para O4/O8.
Solo lectura, sin LAMMPS.

## Adenda 1 — 2026-10-15 20:20 −03 (la primera versión decía «20:47» por error) (POST HOC, tras una prueba de humo con 2 realizaciones; antes de la corrida completa)

**Qué se vio en la prueba de humo:**
1. **Error de implementación en B/B′:** el código mantenía constante la potencia
   **total** (√f·S + √(1 − f)·N), así que la potencia de N crecía. Eso no es lo
   declarado («potencia de N fija»). **Se corrige** al modelo declarado: V = a(t)·S + N,
   con ⟨|N|²⟩ = ⟨|S|²⟩ fija y a(t)² = f_c(t)/(1 − f_c(t)), de modo que la potencia total
   cae de ~10 a ~1.05.
2. **C y E, tal como se declararon, tienen potencia constante.** En ellos, el frame
   de máxima potencia es ruido y el peso w = (P(t) − P_l)/(P_k − P_l) no está definido.
   **El subrogado no es aplicable a C ni a E.** E conserva su función (ξ₁ constante con
   pérdida de correlación temporal). C se reporta con su ξ₁, pero no entra en la
   compuerta.

**Desviación de la compuerta (§4).** Se sustituye C por **C′**: el mismo cambio de
escala (ℓ de 3 a 1, las mismas fases) con la **misma evolución de potencia que B**,
V = a(t)·S_ℓ(t) + N, con N blanco de potencia fija. Predicción declarada para C′:
«más rápido», porque a la misma potencia la escala coherente se acorta y la mezcla de
los extremos no reproduce las formas intermedias. La compuerta queda: B y B′ «dentro»
≥ 70 % **y** C′ «más rápido» ≥ 70 %.

**Diagnóstico R(t):** se reporta R sin normalizar además de R/R_L, porque R_L puede
ser ≈ 0 en campos sin ruido.

## Adenda 2 — 2026-10-15 20:49 −03, escrita antes de ejecutar la prueba (POST HOC respecto de los resultados de P2.1; propuesta por la revisión adversarial, objeciones O1/O2)

**Motivo.** Normalizado por el R de los frames tardíos (R_L), R(t) no separa B de C′.
Pero R **absoluto** los separa por completo en los sintéticos (AUC = 1 en t = 3–4.5,
cálculo del revisor). Falta un nivel de ruido de R calibrado sin usar L.

**Prueba (remuestreo por sectores).** En cada frame de transición t, el anillo [15, 25]
se parte en 8 sectores azimutales de 45°. Cada par de átomos se asigna al sector de su
punto medio.
- K*(d, t) = Σ_s num_s / Σ_s cnt_s, sobre los sectores remuestreados con reemplazo
  (500 réplicas). Se remuestrean igual, de forma independiente, K_pk y K̄_L (este, frame
  a frame dentro de L).
- R_obs(t): el residuo NNLS de K(·, t) frente al cono {K_pk, K̄_L} (definición de P2.1).
- Distribución de ruido: R*(t) = el residuo NNLS de K*(·, t) frente al cono {K*_pk, K̄*_L},
  **centrado**, es decir, R* − R_obs + R_0, donde R_0 es el residuo de las réplicas de
  un frame cuya forma está en el cono. Esto es complicado; **se adopta la versión
  simple** que sigue.
- **Versión adoptada:** ruido de muestreo de la forma, D*(t) = ‖K*(·, t) − K(·, t)‖² /
  ‖K(·, t)‖², más el de los extremos, propagado como D*_pk·α̂² + D*_L·β̂², con (α̂, β̂)
  los coeficientes NNLS. Umbral: el percentil 95 de esa suma, U95(t).
- Un frame «excede» si R_obs(t) > U95(t).

**Compuerta sintética (antes de la MD):** 10 realizaciones de B, B′ y C′ con las
mismas semillas y generador de P2.1. Por realización, «compatible» si la mayoría de los
frames de transición no exceden, y «rechazada» si la mayoría excede.
- Pasa si B y B′ salen «compatibles» en ≥ 70 % y C′ «rechazada» en ≥ 70 %.
- Si no pasa, el resultado en la MD es solo descriptivo.

**Criterio en la MD (fijado ahora, el del revisor):**
- Si en ≥ 5 de 7 corridas la mayoría de los frames de transición excede U95, se
  rechaza B (formas fijas) con ruido calibrado.
- Si en ≥ 5 de 7 la mayoría no excede, la forma es compatible con fija.
- En otro caso, no concluyente.
