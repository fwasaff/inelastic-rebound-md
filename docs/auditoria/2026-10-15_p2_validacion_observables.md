# P2 — Validación del observable de coherencia ξ y robustez del frente de energía

**Fecha:** 2026-10-15. **Rama:** `claude/tau-th-censura-20260911` (HEAD `a5900ef`, más
los cambios sin confirmar del investigador, que no se tocaron).
**Declaración previa:** `docs/research/2026-10-15_p2_declaracion_previa.md`, escrita a
las 16:48 −03, antes de crear los scripts de P2. La adenda 1 (17:10 −03) es post hoc
y está marcada como tal.
**Estado:** análisis del analista + revisión adversarial (§7). No cambia la matriz
viva, la pregunta activa ni `decisions.md`: las actualizaciones se **proponen** en §9.

Etiquetas: **CALCULADO** (número producido aquí, reproducible con el comando de §10),
**INSPECCIÓN VISUAL** (lectura de una figura), **INTERPRETACIÓN**, **EXPLORATORIO**
(decidido tras ver datos), **DESVIACIÓN** (se aparta de la declaración previa).

## Resumen

1. **La implementación hace lo que dice.** ξ₁ recupera la escala de C_amp en campos
   gaussianos y oscilantes, con un sesgo de ±5 % o menos frente a una referencia
   independiente.
2. **ξ no es una longitud de coherencia.**
   - Confunde escala con fracción de energía coherente (B2).
   - En base local, su nivel lo domina el modo axisimétrico largo (B4).
   - ξ₁ está censurado por los dos lados: piso en 1.125 y NaN más allá de dmax.
   - ξ_int no es monótono cuando C oscila (B5).
   - La docstring («ξ ~ λ/2») se equivoca por un factor ≈ 1.7.
3. **Un pulso sin ninguna pérdida de fase, pasado por el pipeline de producción, da un
   «τ_th» finito que crece con la duración del pulso** (B6/B6b). En la MD, la caída de
   ξ coincide aproximadamente con la salida de la energía del anillo (exploratorio).
   La caída de ξ **no** es evidencia de termalización.
4. **El campo que queda tras el pulso no es ruido:** está anticorrelacionado a ~2σ en
   las 7 corridas (revisión O1). El piso de ξ₁ no puede leerse como «calor».
5. **b > 0 se mantiene en todas las variantes.** b′ (P1) sigue siendo compatible con 0
   con la definición de producción, pero con el primer cruce es positivo en todas las
   variantes (+0.04 a +0.09, ≤ 1.9σ tras Birge), y la definición de la edad lo mueve
   entre −0.03 y +0.09. **La cota de P1 subestima la incertidumbre.**
6. **Frente de energía:** la velocidad común se rechaza con la regla declarada. Su
   tendencia con v depende del umbral, y el 15 % es una decisión de análisis.

---

## 1. Definición matemática y código auditado (Parte A)

### 1.1 Dónde está

| Pieza | Archivo:línea | Observaciones |
|---|---|---|
| Selección de la capa y base local | `scripts/medir_coherencia_frente_estela.py:167-176` | Tipo 1, z > z_top − 0.5 (un plano (001)); V_i = (v_ρ, v_φ, v_z) respecto del centro de impacto |
| Centro de impacto | `scripts/leer_dump.py:78-109` (`centro_bola`) | Media temporal del (x, y) de la bola en **todos** los frames del dump (también antes del impacto) |
| Anillos fijos | `medir_coherencia_frente_estela.py:196-198` | [r_q − 10, r_q] con r_q = 25, 40, 50σ (`--r-fijo`, `--ancho-frente` = 10) |
| C_amp(d) | `medir_coherencia_frente_estela.py:110-135` (`correlacion`) | Ver 1.2 |
| ξ₁ | `medir_coherencia_frente_estela.py:138-152` (`xi_de`) | Primer cruce de 1/e, interpolado linealmente |
| ξ_int | `scripts/ajustar_tau_th_7v_int.py:42-46` (`xi_integral`) | Trapecio de C sobre los bins válidos |
| Edad | `ajustar_tau_th_7v_int.py:49-66` (`cargar_int`), `ajustar_tau_th_robusto.py:79-107` (`cargar`) | edad = t − (r_q − r₀)/c, con (c, r₀) la recta del frente sin frames saturados |
| τ_th | `scripts/ajustar_tau_th_censurado.py:58-141` (`tobit`, `tobit_boot`) | ξ = piso + (ξ₀ − piso)·e^(−edad/τ), con censura izquierda en 1.125 (primer cruce) |

### 1.2 Ecuaciones implementadas

Para un anillo A con átomos i ∈ A (posiciones x_i en el plano, velocidades V_i en la
base local de cada átomo) y bins de separación b = [d_b, d_b + Δ), con Δ = 0.25σ y
60 bins hasta d_max = 15σ:

  C_amp(d_b) = Σ_{i<j, |x_i − x_j| ∈ b} V_i·V_j  /  Σ_{i<j, |x_i − x_j| ∈ b} |V_i| |V_j|,

y el bin se marca NaN si tiene menos de 200 pares. En los anillos de producción el
primer bin válido está centrado en **1.125σ** (el primer vecino está a 1.096σ, así
que los bins de d < 1 están vacíos).

- **Normalización.** Es un cociente de sumas, no una covarianza: no hay C(0) = 1, no
  se resta la media y no se divide por la varianza. |C| ≤ 1 por Cauchy–Schwarz,
  término a término. Cada par pesa ∝ |V_i||V_j|, así que lo dominan los átomos de
  mayor amplitud.
- **Media.** No se resta (ni la del anillo ni la local).
- **Velocidades.** Se usan vectores completos (3 componentes en la base local). El
  estimador combina dirección y amplitud: es el coseno medio de los pares, ponderado
  por el producto de las amplitudes.
- **Unidades.** C es adimensional. ξ₁ y ξ_int están en σ (ξ_int = ∫ C dd).
- **ξ₁** = d en el que C cruza 1/e por primera vez, interpolado entre bins. Si el
  primer bin válido ya está por debajo, devuelve d = 1.125 (**censura izquierda**).
  Si C no cruza antes de 15σ, devuelve **NaN** (censura derecha, que el ajuste
  posterior descarta sin tratarla como tal).
- **ξ_int** = trapecio de C sobre los bins válidos, es decir **de 1.125 a 14.875σ**:
  el intervalo [0, 1.125] no se integra, y la integral se trunca en 15σ.
- **Geometría.** Anillos de 10σ de ancho y 15σ de d_max: los pares a d ≲ 10 son
  sobre todo radiales y azimutales, y los de d > 10 son casi solo azimutales (el
  anillo es más estrecho que d_max).

### 1.3 Qué podría medir y qué no (antes de los tests)

| Pregunta | Respuesta matemática |
|---|---|
| ¿Escala de un campo estacionario de media cero? | Sí, **si** el campo es gaussiano, homogéneo y de media cero: C_amp es una función monótona de la correlación por componente ρ(d), así que ξ₁ es la distancia a la que ρ alcanza un valor fijo (algo menor que 1/e, ver B1) |
| ¿Fracción de energía coherente? | Mezclada con la escala: si una fracción f de la potencia está incorrelacionada, C_amp ≈ (1 − f)·C_coh. ξ₁ y ξ_int dependen a la vez de la escala y de f (B2) |
| ¿Movimiento en bloque (media no nula)? | Una media común m da C_amp ≈ \|m\|²/⟨\|V\|⟩², constante en d: ξ₁ → NaN (o censura) y ξ_int → crece con el rango (B4) |
| ¿Coherencia de **fase** en el tiempo? | **No.** C es una correlación espacial en un instante. Un campo con fase aleatoria pero espacialmente suave daría el mismo C que una onda coherente |
| ¿Termalización? | **No**, por sí solo: no compara con una distribución de equilibrio, no separa la parte cinética de la potencial y no mide la equipartición |

| Elemento | ¿Lo fija la física o el análisis? |
|---|---|
| Capa superior, base local | Análisis (elección defendible para un campo axisimétrico) |
| Peso por amplitud | Análisis (objeción 8 de la bitácora: el estimador de versores fabricaba un decaimiento) |
| Anillo de 10σ, r_q = 25/40/50 | Análisis |
| Bins de 0.25σ, ≥ 200 pares, d_max = 15σ | Análisis |
| Umbral 1/e, integral desde 1.125 | Análisis |
| Piso del ajuste (a_red = 1.096 para ξ₁; mediana de edad ≥ 4 para ξ_int) | Análisis (el primero lo justifica la red; el segundo es un parámetro de molestia) |
| Umbral del frente (15 %), recta sin saturados | Análisis (§6) |


---

## 2. Diseño previo de los tests (resumen)

El diseño completo, con el resultado esperado y el criterio de fallo de cada test,
está en `docs/research/2026-10-15_p2_declaracion_previa.md` (§2). En resumen:

| Test | Campo | Propiedad conocida | Fallo declarado |
|---|---|---|---|
| B1 | Gaussiano, ρ = e^(−d²/2ℓ²), ℓ = 1, 2, 3, 5 | Escala ℓ | Sesgo > 20 % o CV > 30 % (ℓ ≤ 3) |
| B2 | B1 (ℓ = 3) + ruido blanco, f_n = 0 … 0.9 | ℓ no cambia | ξ cambia > 20 % ⇒ no es un estimador **solo** de escala |
| B3 | Ruido blanco | Sin correlación | ξ₁ > 1.5 o \|ξ_int\| > 0.3 en > 5 % |
| B4 | Ruido o B1 + media uniforme (pistón + respiración), f_m = 0.05, 0.2, 0.5 | Sin estructura (a) o ℓ = 3 (b) | La versión restada no recupera B3/B1 |
| B5 | Ondas isótropas, ρ = J0(kd), λ = 6, 10, 17 | Cruce de J0 en 0.28λ | ξ₁ difiere > 20 % de R2 |
| B6 | Pulso radial **sin decoherencia** + fondo blanco, T = 1.78 … 3.58 τ, σ_b = 0.03, 0.1, 0.3 | Ninguna pérdida de fase | No es un test de aprobado/suspenso: se mide β = d ln τ_app / d ln T |
| B6b | B6 + patrón fino coherente (ℓ = 2) que viaja con la envolvente | Ninguna pérdida de fase | **EXPLORATORIO** (adenda 1, post hoc) |

**Referencias independientes:**
- R1: la ρ(d) analítica.
- R2: C_amp esperada de un campo gaussiano con correlación ρ, 3ρ/E[|v₁||v₂|], con la
  esperanza calculada por Monte Carlo directo sobre pares de vectores gaussianos (sin
  red, sin bins y sin anillo).

**Implementación bajo prueba:** `correlacion()` y `xi_de()` extraídas por AST del
script de producción, `xi_integral()` y `tobit()` importadas. Las posiciones son las
de la capa superior real (12 960 átomos; anillos de 1044, 1832 y 2356 átomos; primer
bin válido en 1.125σ en los tres).

## 3. Resultados de cada test (CALCULADO)

40 realizaciones por punto en B1–B5 y 10 en B6/B6b. Las cifras son de
`data/outputs/activo/p2_observables/sinteticos_*.log`. «sd» es la desviación entre
realizaciones y el sesgo es respecto de R2.

**[0] Vía rápida frente a `correlacion()` de producción:** max|ΔC| = 2.6×10⁻¹⁵ a
3.9×10⁻¹⁵ en los tres anillos. Se usa la vía rápida en todo lo que sigue.

### 3.1 B1 — escala conocida

| ℓ | R1 (√2ℓ) | R2 | ξ₁ anillo 25 (media ± sd) | ξ₁ anillos 40 / 50 | ξ_int anillo 25 | ∫R2 en bins válidos | ∫₀^15 R2 |
|---|---|---|---|---|---|---|---|
| 1 | 1.414 | 1.515 | 1.588 ± 0.042 (+4.9 %) | 1.594 / 1.588 | 0.388 ± 0.116 | 0.392 | 1.344 |
| 2 | 2.828 | 3.029 | 3.019 ± 0.167 (−0.3 %) | 3.042 / 3.052 | 1.543 ± 0.399 | 1.608 | 2.687 |
| 3 | 4.243 | 4.544 | 4.558 ± 0.360 (+0.3 %) | 4.628 / 4.524 | 2.782 ± 0.517 | 2.925 | 4.031 |
| 5 | 7.071 | 7.573 | 7.748 ± 0.984 (+2.3 %) | 7.580 / 7.620 | 5.573 ± 1.025 | 5.579 | 6.698 |

- **ξ₁ recupera la escala de su referencia** (sesgo ≤ 5 %, CV 3–13 %). **Pasa**, bajo
  el modelo del generador (3 componentes isótropas e independientes, igual que R2).
  Con una sola componente dominante, la misma escala daría ξ₁ ≈ 1.69ℓ en lugar de
  1.51ℓ (revisión O8). En la MD, el reparto entre v_z y v_ρ puede cambiar con la
  edad y con v. Pero
  la referencia correcta es R2, no R1: C_amp ≠ ρ, porque el cociente de sumas infla la
  correlación. ξ₁ está un 7 % por encima de √2ℓ.
- **ξ_int recupera ∫R2 sobre los bins válidos** (sesgo ≤ 5 % en el anillo 25; hasta
  +10 % en los otros con ℓ = 1). Su CV es grande (13–30 %): con ℓ = 1 llega a 0.30,
  justo en el límite del criterio declarado.
  **No es la escala integral del campo:** omite el tramo [0, 1.125], de modo que con
  ℓ = 1 vale 0.39 frente a ∫₀^∞ = 1.34. Es una integral desde el primer vecino.
- **dmax:** con ℓ = 5, ξ_int vale 3.86, 5.26 y 5.57 con dmax = 6, 10 y 15. Para
  ℓ ≤ 1 no depende de dmax.
- **Media restada:** ξ₁ baja 1–7 % y ξ_int 8–20 % (es el sesgo esperado al restar la
  media muestral de un campo con ℓ no despreciable frente al anillo).

### 3.2 B2 — misma escala, distinta fracción coherente

| f_n | R2 | ξ₁ (anillo 25) | ξ_int | ∫R2 en bins | ξ_int media restada |
|---|---|---|---|---|---|
| 0 | 4.544 | 4.586 ± 0.333 | 2.848 | 2.925 | 2.366 |
| 0.1 | 4.330 | 4.411 ± 0.402 | 2.704 | 2.667 | 2.253 |
| 0.3 | 3.772 | 3.794 ± 0.276 | 2.103 | 2.120 | 1.774 |
| 0.5 | 2.858 | 2.831 ± 0.433 | 1.416 | 1.540 | 1.175 |
| 0.7 | sin cruce (< 1/e en d → 0⁺) | **1.125 (100 % censurado)** | 0.912 | 0.934 | 0.772 |
| 0.9 | ídem | **1.125 (100 %)** | 0.330 | 0.313 | 0.262 |

**Fallo declarado como «estimador de escala»:** a ℓ fijo, ξ₁ cae un 38 % al pasar de
f_n = 0 a 0.5 y queda en el piso con f_n ≥ 0.7; ξ_int cae ∝ (1 − f_n). Los dos
estimadores **coinciden con su referencia** (el código hace lo que dice), pero la
referencia mezcla escala y fracción coherente. **ξ no separa «el campo coherente es
más corto» de «hay más energía incoherente».**

### 3.3 B3 — ruido blanco

ξ₁ = 1.125 en el 100 % de las realizaciones (el piso; censurado). ξ_int = −0.004 ± 0.021,
0.003 ± 0.024 y 0.006 ± 0.018 en los tres anillos. **Pasa.** Respuesta a la pregunta de
la revisión: **sí, ξ₁ produce un valor finito (1.125) en un campo sin coherencia**, y
ese valor es el piso de censura, no una longitud.

**La implicación inversa no vale** (revisión O1, comprobado en §7). ξ₁ = 1.125 solo
significa que C(1.125) < 1/e. Al piso llegan también un campo coherente diluido (B2,
f_n ≥ 0.7) y un campo estructurado y anticorrelacionado, que es el caso de la MD
tardía.

### 3.4 B4 — media no nula

| Campo | f_m | ξ₁ sin restar | ξ_int sin restar | ξ₁ restada | ξ_int restada |
|---|---|---|---|---|---|
| ruido + media (B4a) | 0.05 | 1.125 | **0.82** | 1.125 | −0.01 |
| | 0.2 | 1.125 | **3.27** | 1.125 | −0.02 |
| | 0.5 | **NaN (40/40)** | **7.82** | 1.125 | −0.02 |
| ℓ = 3 + media (B4b) | 0 (= B2 f_n = 0) | 4.59 | 2.85 | 4.41 | 2.37 |
| | 0.05 | 4.80 | 3.42 | 4.51 | 2.65 |
| | 0.2 | 5.69 | 5.08 | 4.43 | 2.45 |
| | 0.5 | NaN (39/40) | 8.94 | 4.32 | 2.31 |

- **Sin restar, una media del 5 % de la KE produce ξ_int = 0.8σ en un campo sin
  estructura**, y una del 20 % produce 3.3σ. Con f_m = 0.5, ξ₁ es NaN (C no cruza 1/e).
- **Restando la media del anillo** se recupera B3 (ξ_int ≈ 0) y, en B4b, ξ₁ ≈ 4.3–4.5,
  que es el valor de B2 con la media restada. **Pasa.**
- En la MD (§5.3), la fracción de KE en la media del anillo durante el paso del pulso
  es f_mean ≈ 0.04–0.30. Según B4, eso basta para producir ξ_int de hasta varios σ sin
  ninguna estructura adicional.
- **Advertencia (revisión O4).** En la base local, «la media del anillo» es la
  componente axisimétrica de longitud de onda mayor que el anillo, es decir, la parte
  coherente de la propia onda, y no un contaminante. Restarla no **corrige** ξ:
  convierte el observable en otro, el de la escala del residuo por debajo del ancho del
  anillo. Las variantes V1, V2 y V4 son filtros pasa-alto y miden otra cantidad.

### 3.5 B5 — correlación oscilante

| λ | R1 (cruce de J0) | R2 | ξ₁ (3 anillos) | λ/2 (docstring) | ξ_int dmax 6 / 10 / 15 | ∫R2 en bins (anillo 25) |
|---|---|---|---|---|---|---|
| 6 | 1.673 | 1.756 | 1.781 / 1.783 / 1.782 | 3.0 | — / — / 0.16 | 0.144 |
| 10 | 2.788 | 2.926 | 2.917 / 2.926 / 2.924 | 5.0 | 0.77 / 0.02 / 0.86 | 0.905 |
| 17 | 4.740 | 4.974 | 4.916 / 4.939 / 4.945 | 8.5 | 3.01 / 2.08 / 0.61 | 0.590 |

- **ξ₁ recupera su referencia** (sesgo ≤ 1.5 %). **Pasa.** Para una onda de longitud λ,
  ξ₁ ≈ **0.29λ**, no λ/2 como afirma la docstring de producción (línea 23: «Onda
  coherente de longitud lambda → xi ~ lambda/2»). Esa frase sobreestima ξ por un
  factor ≈ 1.7.
- **ξ_int no es monótono en λ ni en dmax** con correlaciones oscilantes: λ = 17 da
  menos ξ_int que λ = 10 con dmax = 15, y con λ = 17 ξ_int pasa de 3.0 a 0.6 al pasar
  dmax de 6 a 15. **Con cruces de signo, ξ_int no tiene una interpretación de escala
  estable.**
- La red deja bins vacíos (< 200 pares) entre capas de vecinos: C(d) tiene huecos
  (figura `fig_p2_sinteticos.png`, panel B5).

### 3.6 Bochner

**Qué se evalúa.** El test se aplica a la covarianza con la media restada y
normalizada (V2), en el anillo [15, 25], mediante
S(k) = 1 + (2/N) Σ_b C_b n_b J0(k d_b). Es la transformada de Hankel discreta de un
campo muestreado en puntos, con su término propio.

**Bajo qué hipótesis debería salir S ≥ 0.** Si el campo es estacionario e isótropo y
se suman todos los pares, S(k) es un módulo al cuadrado promediado y no puede ser
negativo.

**Qué la rompe aunque el campo sea válido:** el corte en dmax = 15σ, el anillo finito
y el promedio angular.

- **Calibración** con campos cuya covarianza verdadera es definida positiva: min S /
  max S = +0.009 (ℓ = 1), −0.018 (ℓ = 3), −0.010 (ℓ = 5), −0.075 (λ = 6) y −0.214
  (λ = 17). La truncación sola produce negatividad de hasta −0.21 cuando hay
  correlaciones de largo alcance.
- **MD** (V2, h10 y h140, edades 0.4–4.9 τ): min S / max S entre −0.027 y +0.142.
- **Conclusión:** la MD **no viola Bochner más allá de lo que produce la truncación**
  en campos válidos. La calibración usa la C **promediada** sobre 40 realizaciones y la
  MD un solo fotograma (revisión O7). Una realización individual produciría aún más
  negatividad, así que la conclusión se refuerza. El test, con dmax = 15σ, **no discrimina** nada. A C_amp (V0) no
  se le aplica: no es una covarianza.

### 3.7 B6 — pulso sin decoherencia (el test de H3)

**Fallos registrados** (todos con el pipeline de producción, sin modificarlo):
1. **Pulso suave, primer cruce:** como λ ≈ c·T ≳ dmax, C_amp no baja de 1/e durante
   el paso, así que ξ₁ = NaN y producción lo **descarta**. El Tobit solo ve los puntos
   censurados después del paso y da τ → 0 o valores absurdos (ξ₀ hasta 10¹⁷). **El
   primer cruce no puede medir un pulso más largo que dmax:** es una censura por la
   derecha que el pipeline trata como dato ausente.
2. **σ_b = 0.3:** el fondo domina el perfil de KE, el umbral del 15 % se satura y la
   «recta del frente» sale con c = 1–76σ/τ. La edad no tiene sentido y τ_app tampoco.
   **El detector del frente exige que la KE del pulso supere con holgura la del fondo.**
3. Los τ del pulso suave con primer cruce y con σ_b = 0.3 se reportan en el log pero
   **no se interpretan**.

**Resultados interpretables** (mediana de 10 realizaciones; σ_b = 0.1 salvo indicación):

| Caso | τ_app para T = 1.78, 2.23, 2.61, 3.20, 3.58 | τ_app/T | β = d ln τ_app/d ln T |
|---|---|---|---|
| B6 suave, integral | 0.96, 1.35, 1.70, 2.34, 2.76 | 0.54 → 0.77 | +1.50 |
| B6 suave, primer cruce **con la media restada** | 0.77, 1.03, 1.28, 1.61, 1.65 | 0.43 → 0.46 | +1.23 |
| **B6b, primer cruce** | 0.73, 1.10, 1.42, 1.87, 2.31 | 0.41 → 0.65 | **+1.65 ± 0.03** |
| **B6b, integral** | 1.00, 1.50, 1.96, 2.53, 3.13 | 0.56 → 0.87 | **+1.63 ± 0.02** |
| B6b, σ_b = 0.03, primer cruce | 0.97, 1.46, 1.68, 2.72, 3.52 | 0.55 → 0.98 | +1.74 ± 0.04 |
| B6b, σ_b = 0.03, integral | 1.38, 1.92, 2.50, 3.67, 4.91 | 0.78 → 1.37 | +1.69 ± 0.02 |

(Las σ de β son el error de la media entre realizaciones de un modelo casi
determinista: miden la reproducibilidad del toy, no una incertidumbre física. La
tabla usa medianas y β usa medias de log filtradas; la mediana oculta un τ_int = 589
en «B6 suave, σ_b = 0.1, T = 3.20», un ajuste degenerado.)

**Controles de B6 suave** (σ_b = 0.1, 4–5 realizaciones). **EXPLORATORIOS**: solo el
muestreo de 0.05 τ estaba declarado; la edad real y los anchos se añadieron después:
- Edad con la llegada real del pico (r/c) en lugar del frente detectado: β(integral) = +1.60.
- Muestreo cada 0.05 τ en lugar de 0.25 τ: β(integral) = +1.55 (frente a +1.50).
- Anillo de 15σ: β(integral) = +1.53.
- Anillo de 5σ: el Tobit es inestable (β = −11.5 ± 11.0).

En estos controles el primer cruce sigue degenerado, por el fallo 1.

**Lectura (CALCULADO + INTERPRETACIÓN):**
- **Un campo sin ninguna pérdida de fase, pasado por el pipeline de producción, da un
  «τ_th» finito que crece con la duración del pulso.** τ_app/T cae en 0.4–1.4, el
  mismo orden que la MD (τ_th/τ_c = 0.58–0.77 con el primer cruce y 1.11–1.47 con la
  integral).
- **β = 1.10–1.74** según el estimador, la resta de la media y σ_b; la fila de B6
  suave «integral, media restada» da +1.10.
  - En un caso interpretable (primer cruce con la media restada, σ_b = 0.1), τ_app/T
    vale 0.43–0.50, **casi constante**.
  - El toy **no confirma ni excluye** τ_app ∝ T (corregido tras la revisión O2; la
    versión anterior decía que «no se reproduce»).
- **Su único resultado firme:** una caída finita de ξ, con un τ_app que crece con la
  duración de la fuente, **no requiere pérdida de fase**. Es una prueba de existencia.
- **Que el orden de magnitud coincida con la MD no discrimina nada:** es lo esperable
  en cualquier mecanismo cuya única escala sea la fuente.
- La MD da τ_th ∝ τ_c^(1.15 ± 0.15) (b/b_c = 0.274/0.239). El toy **no es un modelo
  cuantitativo** de la MD:
  - su fondo es ruido blanco, mientras que el campo tardío de la MD es estructurado
    (§7, O1);
  - sus parámetros no se ajustaron a la MD.
- Precisión sobre B6b (O2): el patrón fino está **congelado** en posiciones fijas y lo
  barre la envolvente. No «viaja con el pulso», como decía la adenda.

## 4. Comparación con las referencias independientes

| Propiedad | ξ₁ | ξ_int | Estado |
|---|---|---|---|
| Escala de un campo gaussiano de media cero (B1) | Recupera R2 (≤ 5 %); R2 ≈ 1.07·√2ℓ | Recupera ∫R2 desde 1.125σ, con CV 13–30 % | **Válido** como escala de C_amp en ese caso ideal |
| Escala con ruido incoherente (B2) | Cae y se censura (f_n ≥ 0.7) | ∝ (1 − f_n) | **Confunde escala y fracción coherente** |
| Sin coherencia (B3) | 1.125 = piso censurado | ≈ 0 | Correcto, pero ξ₁ «finito» es una censura |
| Media no nula (B4) | Censura o NaN | Crece ≈ 16 × f_m | **Dominado por la media**; restarla lo corrige |
| Correlación oscilante (B5) | Recupera R2 (≤ 1.5 %); ≈ 0.29λ | No monótono en λ ni en dmax | ξ₁ válido; **ξ_int inválido** |
| Pulso > dmax (B6) | NaN, descartado ⇒ ajuste degenerado | Meseta saturada ≈ dmax | **Fallo del primer cruce** |
| Paso de un pulso sin decoherencia (B6/B6b) | τ_app crece con T | τ_app crece con T | **Produce un «τ_th» sin decoherencia** |

## 5. Sensibilidad espacial y temporal en los datos reales (Parte C)

### 5.1 Validación de la extracción (CALCULADO)

Se procesaron las **7** corridas.
- r_f(15 %) coincide **exactamente** con el de producción en las 7.
- V0 coincide con `C_X` de `fig_coherencia_Cd.npz` a ≤ 7.3×10⁻⁸ en h28.15, h56.93,
  h79.03 y h109.
- **DESVIACIÓN de la declaración (criterio max|ΔC| < 10⁻⁴):** en h10, h17 y h140 hay
  **una** pareja anillo–frame de entre 210 y 216 con |ΔC| de 1.7×10⁻³, 6.7×10⁻⁴ y
  6.1×10⁻⁴.
  - Efecto: |Δξ₁| ≤ 0.002 y |Δξ_int| ≤ 0.008.
  - Causa probable (no verificada átomo a átomo): el redondeo en float32 del centro de
    impacto mueve de lado del borde del anillo a un átomo.
  - **Prueba de que no afecta:** V0 reproduce los τ del log de producción (§5.2).

### 5.2 τ_th por variante (CALCULADO; bootstrap de 100, edad ≤ 6 τ, la misma edad y los mismos frames que producción)

Exponentes: b frente a ε; b′ el de τ_th/τ_c (τ_c de P1, reproducido: 3.575 … 1.780).

| Variante | Estimador | τ_th (h10 … h140) | b | b′ (7) | b′ (sólido 4) |
|---|---|---|---|---|---|
| **V0 producción**, ancho 10 | primer cruce | 2.43 2.47 1.76 1.29 1.22 1.15 1.18 (= log de producción) | +0.274 ± 0.035 | +0.040 ± 0.035 | +0.072 ± 0.061 |
| V0, ancho 10 | integral | 4.07 4.72 3.38 2.91 2.54 2.12 2.06 (= log) | +0.257 ± 0.067 | +0.023 ± 0.067 | −0.053 ± 0.114 |
| V1 −media | primer cruce | 2.34 2.05 1.67 1.13 1.12 1.07 1.13 | +0.284 ± 0.036 | +0.049 ± 0.036 | +0.118 ± 0.061 |
| V1 −media | integral | 2.50 3.13 2.59 1.95 1.53 1.50 1.56 | +0.212 ± 0.041 | −0.024 ± 0.041 | −0.089 ± 0.068 |
| V2 covarianza | primer cruce | 2.37 1.93 1.45 1.08 1.09 1.03 1.09 | +0.305 ± 0.038 | +0.069 ± 0.038 (1.8σ) | +0.153 ± 0.060 (2.6σ) |
| V2 covarianza | integral | 2.63 2.99 2.37 1.89 1.53 1.50 1.57 | +0.209 ± 0.039 | −0.027 ± 0.039 | −0.071 ± 0.066 |
| V3 solo v_z | primer cruce | 2.38 2.37 1.73 1.15 1.22 1.04 1.06 | +0.303 ± 0.038 | +0.070 ± 0.038 (1.8σ) | +0.120 ± 0.065 |
| V3 solo v_z | integral | 5.03 5.71 3.73 3.24 2.77 2.13 2.12 | +0.355 ± 0.117 | +0.115 ± 0.117 | +0.030 ± 0.186 |
| V4 −axisimétrico | primer cruce | 2.24 1.95 1.53 1.00 1.05 0.97 1.11 | +0.298 ± 0.050 | +0.063 ± 0.050 | +0.137 ± 0.084 |
| V4 −axisimétrico | integral | 2.25 3.12 2.45 1.94 1.37 1.39 1.59 | +0.196 ± 0.064 | −0.042 ± 0.064 | −0.119 ± 0.095 |
| V0, **ancho 5** | primer cruce | 1.71 2.64 0.88 **0.00** 0.82 1.09 1.01 | (ajuste degenerado en h56.93) | — | — |
| V0, ancho 5 | integral | 2.81 2.80 2.14 2.31 2.06 1.86 1.88 | +0.138 ± 0.049 | −0.095 ± 0.049 (1.9σ) | −0.133 ± 0.075 |
| V0, **ancho 15** | primer cruce | 2.39 1.91 1.69 1.04 1.04 0.99 1.08 | +0.326 ± 0.034 | **+0.090 ± 0.034 (2.6σ)** | **+0.164 ± 0.053 (3.1σ)** |
| V0, ancho 15 | integral | 3.77 4.04 3.62 2.95 2.59 2.22 2.09 | +0.236 ± 0.054 | −0.004 ± 0.054 | −0.109 ± 0.111 |
| V0, ancho 10, dmax 6 | integral | 2.88 4.36 2.87 2.19 1.89 1.63 1.60 | +0.213 ± 0.035 | −0.020 ± 0.035 | −0.095 ± 0.059 |
| V0, ancho 10, dmax 10 | integral | 3.55 4.49 3.04 2.64 2.28 1.91 1.86 | +0.254 ± 0.054 | +0.017 ± 0.054 | −0.056 ± 0.082 |
| V1, dmax 6 / 10 | integral | (ver log) | +0.221 / +0.222 | −0.011 / −0.014 | −0.074 / −0.091 |

**Lectura:**
1. **b > 0 sobrevive en todas las variantes** (b = 0.14–0.36, de 2.6σ a 9.5σ). La
   caída de ξ con la edad se acorta a alta v con cualquier definición, también
   restando la media o quitando el campo axisimétrico. Eso **no** es evidencia de un
   mecanismo, porque B6 muestra que la cinemática lo produce.
2. **b′ depende de la definición; hay que separar estimadores** (corregido tras la
   revisión O3).
   - **Primer cruce:** b′ es positivo en las 6 variantes (V0–V4 y ancho 15), de
     **+0.040 a +0.090**, y su dispersión (~0.05) es comparable a σ (0.035).
     - Con ancho 15 y las 7 corridas: +0.090 ± 0.034 (2.6σ), que queda en **1.9σ** con
       la corrección de Birge (χ²/gl = 8.6/5).
     - Con ancho 15 y el subconjunto sólido: +0.164 ± 0.053, que queda en **2.4σ** tras
       Birge (2 grados de libertad, sobre ~34 ajustes).
     - El ancho 5 con primer cruce da −0.047 ± 0.071 con 6 corridas: h56.93 se excluye
       porque su ajuste es degenerado (τ = 0).
     - El ancho 15 usa el anillo [10, 25], que llega al campo cercano.
   - **Integral:** |b′| < 2σ y de signo variable (−0.095 a +0.115). Ya en P1 no era
     restrictivo, y B5 muestra que no es una escala estable.
   - **Lectura:** con la regla de D-003, la definición de producción sigue en
     «compatible con 0», y ninguna variante pasa de 2σ tras Birge con las 7 alturas.
     Pero las variantes del primer cruce son **todas positivas**, y el IC95 superior
     sube a ≈ 0.15 con el ancho 15 o con u = 0.20 (§6.2). **La cota de P1 (+0.11)
     subestima la incertidumbre.**
   - El sistemático dominante es **la definición de la edad** (§6.2), no la variante
     de C.
   - Prueba pendiente: bootstrap **pareado** de b′(variante) − b′(V0) sobre los mismos
     fotogramas.
3. **Restar la media cambia el nivel, no la tendencia.** La «media» es aquí el modo
   axisimétrico largo (O4): las variantes miden otra cosa, no la misma corregida.
   - ξ_int: ξ₀ baja de 2.9–4.4 a 0.8–1.6σ y τ_int baja de 2.1–4.7 a 1.5–3.1 τ.
   - ξ₁ cambia poco: ξ₀ baja un 10–25 %.
   
   Por tanto, el **nivel** de ξ_int (V0) lo domina la media del anillo, como predice
   B4. **No se recomienda interpretar ξ_int de producción como una longitud.**
4. **El ancho del anillo importa.** Con 5σ el primer cruce es inestable (τ = 0 en
   h56.93). Con 15σ cambia b′ en +0.05. La escala del anillo es comparable a la de los
   modos dominantes, lo que es coherente con B6 y B4.
5. **dmax** cambia τ_int un 10–30 % (h10: 2.88 / 3.55 / 4.07 con dmax 6 / 10 / 15), pero
   no cambia b′ más allá de ±0.04.

### 5.3 Descriptivo: energía del anillo y caída de ξ

Datos de la tabla [3] de `analisis_real.log` y de la figura `fig_p2_real.png`.
- **CALCULADO:** durante el paso del pulso por el anillo de 25σ, f_mean = 0.04–0.30 y
  f_axi = 0.39–0.82 (h10, h28.15, h140). Al irse el pulso, la KE del anillo cae a
  ~0.1 de su máximo, f_axi a 0.07–0.15 y f_mean a ≈ 0.001.
- **INSPECCIÓN VISUAL:** en los tres casos, ξ₁ y ξ_int caen **en el mismo intervalo de
  edad** que la KE del anillo. Después de la caída, ξ_int (V0) es **negativo**
  (−0.1 a −0.3): la «meseta final» del ajuste integral no es cero.
- **EXPLORATORIO** (`auxiliar_p2_paso_pulso.py`, definido tras ver la tabla):
  - Para ξ₁, solo el anillo de 25σ tiene los dos tiempos dentro de la ventana. Para
    ξ_int entran además 2–3 casos del anillo de 40σ.
  - ξ₁ llega al piso **+0.36 ± 0.28 τ** (~1.5 fotogramas) después de que la KE del
    anillo cae al 30 % de su máximo (n = 7).
  - El umbral del 30 % es el mejor de tres, elegido después de ver la tabla. Con el
    20 % y el 50 %, r = 0.54 y 0.81.
  - La correlación r = 0.92 la impulsan h10 y la dependencia común con τ_c: sin h10,
    r = 0.65; el r parcial dado τ_c es 0.62 (revisión O5).
  - Los cortes ξ₁ ≤ 1.13 y ξ_int < 0.5 también son post hoc.
  - **Interpretación (no prueba):** la caída de ξ coincide aproximadamente con la
    **salida de la energía** del anillo, que es lo que espera H3.
  - **Matiz importante (O1, §7):** lo que queda tras el paso **no es ruido**. C(d)
    vale −0.3 a −0.4 en d ≈ 1.6–2.1σ en las 7 corridas. El revisor hizo además un nulo
    de dilución rápido y aproximado (no validado): ξ₁ cae más **despacio** que la
    simple mezcla de «C durante el pulso» y «C tardío» en 6 de 7 corridas. No se
    adopta, porque la mezcla lineal de C_amp no es exacta; queda como prueba
    pendiente.
- h10, anillo de 25σ: la KE del anillo tiene **dos máximos** (edad ≈ −0.5 y 1.9 τ).
  Concuerda con la fuente con cola de h10 vista en P1 (§2). Causa no determinada.
- El salto ξ₁ = 8.78σ de h28.15 (edad 1.81), ya documentado en la docstring de
  producción, sigue en los datos. Con la media restada desaparece (1.69).

### 5.4 Muestreo temporal

- El dump es cada 0.25 τ. La caída de ξ en la MD ocurre en 0.5–1 τ (2–4 frames).
- En B6 (pulso suave), muestrear cada 0.05 τ en lugar de 0.25 τ deja β(integral) en
  +1.55 frente a +1.50, y τ_app cambia ≤ 10 % (log de `pulso_extra`).
- **No se puede** separar con este muestreo una caída abrupta (escalón) de una
  exponencial con τ ≲ 0.5 τ.
- Un solo instante no sufre aliasing; cualquier análisis temporal (coherencia de fase
  en t) sí lo sufriría (auditoría §9).

### 5.5 Qué es límite físico del muestreo y qué es problema del estimador

| Límite | Tipo |
|---|---|
| Ventana lateral (frente en el borde a 8.7–9.8 τ): solo el anillo de 25σ cubre edades > 3 τ | Físico (tamaño de la caja) |
| Dump de 0.25 τ: transiciones < 0.5 τ sin resolver | Físico (muestreo) |
| ξ₁ censurado en 1.125 (primer vecino) | Del estimador (bins) y de la red |
| ξ₁ = NaN para estructuras > dmax, descartado en el ajuste | **Del estimador** |
| ξ_int dominado por la media del anillo (en base local, el modo axisimétrico largo: parte de la onda) | Del estimador **y** de la elección de base; restarla cambia el observable (O4) |
| ξ mezcla escala y fracción coherente | **Del estimador** (no lo arregla restar la media: B2) |
| Dependencia del ancho del anillo (b′ ± 0.05) | Del estimador y la geometría |

## 6. Frente de energía (Parte D, separado de ξ)

**Definición** (`medir_coherencia_frente_estela.py:180-187`):
- r_f = el centro del bin más externo con KE media ≥ u × el máximo del perfil.
- El perfil son 60 bins de igual área, solo de la capa superior.
- El **máximo incluye el cráter**, así que el umbral es relativo a un máximo que
  cambia en el tiempo.
- Se usan los frames con r_f − 10 > 5. La recta se ajusta sin los frames saturados
  (producción, aguas abajo).

**¿El 15 % tiene una razón física?** El código lo declara como parámetro
(`--umbral 0.15`, «fracción del pico de KE que define el borde del frente»). No
encontré en el código ni en la bitácora una justificación física independiente:
**es una decisión de análisis.**

**Ventana:** el primer frame saturado llega a t − t_imp = 8.70–9.80 τ según la corrida
y el umbral.

### 6.1 Velocidad por umbral (CALCULADO; σ formales de MCO, optimistas porque r_f está cuantizado por bins de ~0.8σ y autocorrelacionado)

| u | c (h10, h17, h28.15, h56.93, h79.03, h109, h140) [σ/τ] | dc/dv | AIC M1 / M2 / M3 | Excepciones |
|---|---|---|---|---|
| 0.10 | 5.95 5.91 5.63 6.11 6.25 6.21 6.27 | +0.22 ± 0.04 | −76.9 / −30.1 / +87.9 | — |
| 0.15 | 5.90 5.80 5.66 5.83 6.04 6.08 6.18 | +0.17 ± 0.04 | −94.1 / −64.2 / +72.7 | — |
| 0.20 | 5.95 5.84 5.62 5.74 5.72 5.92 5.94 | +0.01 ± 0.03 | −226.8 / −198.6 / +99.9 | — |
| 0.30 | 7.03 4.67 5.62 5.80 5.89 6.09 **2.88** | (no fiable) | 493.8 / 613.8 / 630.2 | **Detector roto** en h10 (sin frames antes de 4.8 τ), h17 y h140 (la «saturación» no se detecta y entran frames tras la reflexión, hasta 14–17 τ) |

- **Pendiente común (M2) frente a pendientes propias (M1):** M1 es mejor por AIC con
  **todos** los umbrales (ΔAIC = 28–47 con u ≤ 0.20). Con u = 0.10 y 0.15 la
  pendiente crece con v; con u = 0.20 no. **Regla declarada:** «velocidad común» solo
  si M2 no es peor que M1 con todos los umbrales ⇒ **rechazada**. El rechazo se
  mantiene también con σ de bootstrap por bloques de 4 fotogramas (revisión O6):
  χ²(6) = 42.6 / 34.6 / 30.0 para u = 0.10 / 0.15 / 0.20, con p < 10⁻⁴.
  Con σ por bloques, dc/dv = +0.169 ± 0.043, +0.149 ± 0.041 y +0.018 ± 0.027: **la
  tendencia con v solo aparece con u ≤ 0.15.**
- **Dependencia temporal:** con u = 0.15, la pendiente de la segunda mitad supera a la
  de la primera en 6 de 7 corridas (h140: 5.35 → 6.61; prueba de signo p = 0.06).
  - Con σ por bloques, la curvatura es positiva y significativa (> 2.5σ) solo en
    **3 de 7** (h10, h109, h140); h17 es negativa.
  - Lectura: el frente **acelera en algunas corridas**; no es una recta universal.
- **Precisión:** el máximo de referencia del umbral está en el cráter solo en t ≲ 2 τ;
  después es el pico del propio pulso (revisión O6).
- **Máximo de KE fuera del cráter** (sin umbral): avanza a 2.6–5.7σ/τ según el umbral de selección de frames, más despacio que
  el frente de umbral y creciendo con v (h10: 2.6–3.8; h140: 5.0). El borde delantero
  y el máximo de energía viajan a velocidades distintas: el paquete se ensancha.
- **Distinción:** ninguna de estas es una velocidad de fase ni de grupo. Una velocidad
  de fase exige seguir una fase (cruce por cero de v_z) y una de grupo exige la
  relación de dispersión. El frente de umbral mide dónde la KE supera una fracción de
  un máximo que cambia con el tiempo. **La identificación de modo (Rayleigh, placa,
  P/S) sigue sin datos** (P3).
- **¿Es comprobable una velocidad común?** Sí, y **se rechaza** según la regla
  declarada. Lo que **no** se puede atribuir a la física es la **magnitud y el signo**
  de la diferencia entre corridas (0.3–0.6σ/τ): es del orden del efecto de cambiar el
  umbral (0.1–0.6σ/τ) y desaparece con u = 0.20.

### 6.2 Efecto de la edad (umbral y recta) sobre τ_th (CALCULADO; **EXPLORATORIO / DESVIACIÓN**: no estaba en la declaración, que fijaba «la misma edad». Se usan los fotogramas y la máscara de saturación del 15 % de producción, y solo cambia la edad)

| Edad | b′ primer cruce | b′ integral |
|---|---|---|
| u = 0.10, propia / M2 / M3 | −0.016 / −0.025 / −0.017 | −0.001 / −0.013 / −0.017 |
| **u = 0.15 (producción)**, propia / M2 / M3 | **+0.037** / +0.037 / +0.010 | +0.037 / −0.006 / −0.024 |
| u = 0.20, propia / M2 / M3 | **+0.084 ± 0.035 (2.4σ)** / +0.085 (2.4σ) / +0.038 | +0.031 / +0.037 / −0.047 |
| u = 0.30 (detector roto en 3 corridas) | +0.047 / **+0.125 (4.0σ)** / +0.039 | +0.032 / +0.168 / −0.006 |

(La fila u = 0.15 «propia» da +0.037 y no +0.040 como en §5.2, porque aquí la recta
se ajusta sobre los frames del perfil extraído y allí sobre los de producción; la
diferencia es ≤ 0.003.)

- **La conclusión de P1 sobre b′ depende de la definición de edad.** Con umbrales
  sanos (0.10–0.20), b′ va de −0.025 a +0.085. El valor de 4σ con u = 0.30 sale de un
  detector roto y **no se interpreta**. Esta exclusión se decidió después de ver los
  datos; el diagnóstico del detector está en §6.1.
- La recta común (M3) acerca b′ a cero en todos los umbrales sanos.
- No se elige ningún umbral; se reportan todos.

## 7. Revisión adversarial

La revisión la hizo `revisor-critico` en solo lectura, sobre los `.npz` y logs ya
extraídos y con sus propios scripts de control en el scratchpad de la sesión. Verificó
de forma independiente 13 cifras; las tres discrepancias que encontró (rangos de
f_mean/f_axi, 7.3×10⁻⁸ y el número de variantes) ya están corregidas. Respuestas:

| # | Objeción | Veredicto del revisor | Respuesta (con evidencia) | Cambio en el informe |
|---|---|---|---|---|
| O1 | Llegar al piso ξ₁ = 1.125 no significa ausencia de correlación; el campo tardío de la MD no es ruido blanco | No se sostiene la equivalencia «piso ⇒ incoherente» | **Confirmado en las 7 corridas** (`auxiliar_p2_campo_tardio.py`, anillo de 25σ, edad ≥ 4 τ): en **todos** los fotogramas, max\|z\| = 20–32 frente a la sd de C(d) del ruido blanco (B3). C medio = −0.31 a −0.43 en d = 1.62–2.12σ, con el mismo signo y la misma capa en todas | §3.3, §3.7, §5.3 y §8. **Nuevo hallazgo:** el residuo tras el pulso es un campo estructurado a escala de la red (anticorrelación con 2º–3er vecino), no velocidades independientes. **No es equilibrio térmico** en el sentido canónico (donde C = 0) |
| O2 | La lectura de B6 seleccionaba exponentes; el «mismo orden» no discrimina | Se sostiene con matices | Aceptada. β = 1.10–1.74; un caso es ≈ ∝ T. B6 es solo una prueba de existencia | §3.7 reescrito; B6b descrito como patrón congelado |
| O3 | «b′ no es robusto» mezcla estimadores; el 3.1σ está inflado | Se sostiene con matices | Aceptada. Primer cruce: todas positivas (+0.04 a +0.09), ≤ 1.9σ con Birge (2.4σ en el subconjunto sólido). Integral: \|b′\| < 2σ | §5.2 punto 2 reescrito; la cota de P1 sigue siendo demasiado estrecha |
| O4 | En la base local, la «media» es el modo axisimétrico largo (la onda misma) | Se sostiene con matices | Aceptada. Restarla cambia el observable, no lo corrige. ξ_int(V0) − ξ_int(V1) = 15.1·f_mean + 0.77 (r = 0.61, cálculo del revisor): la media explica parte del nivel, no todo | §3.4, §5.2, §5.5 |
| O5 | Análisis post hoc sin la etiqueta EXPLORATORIO | Se sostiene con matices | Aceptada | §6.2 marcado como EXPLORATORIO / DESVIACIÓN; controles de B6 marcados; exclusiones (u = 0.30, ancho 5) señaladas; §5.3 matizado (sin h10, r = 0.65) |
| O6 | Frente: «velocidad común rechazada» resiste; «acelera» solo en parte | Lo primero se sostiene; lo segundo, con matices | Aceptada; el bootstrap por bloques es del revisor | §6.1 |
| O7 | Bochner: la calibración usa C promediada y la MD un solo fotograma | «No discrimina» se refuerza | Aceptada | §3.6 |
| O8 | R2 comparte supuestos con el generador (3 componentes isótropas) | Se sostiene con matices | Aceptada. El revisor verificó el RFF y R2 con un MC propio (ξ₁/ℓ = 1.514) | §3.1 |
| O9 | Discrepancias numéricas menores | — | Corregidas | §5.1, §5.2, §5.3 |

**Prueba que el revisor considera más barata y con mayor poder** (no adoptada como
resultado):
- **Método:** un nulo de dilución, C_pred(d, edad) = w·C(d, pico) + (1 − w)·C(d, tardío)
  con w tomado de la KE del anillo.
- **Corrida rápida del revisor:** en 6 de 7 corridas, el ξ₁ medido cae más
  **despacio** que la dilución.
- **Por qué no se adopta:**
  - la mezcla lineal de C_amp no es exacta, porque el denominador no se mezcla
    linealmente y el C tardío es anticorrelacionado;
  - no estaba declarada;
  - antes de usarla hay que validarla en B6, donde se conoce la verdad.
- **Queda como la primera prueba pendiente (§9).**

**Pruebas mínimas que el revisor propone para cada limitación:**
- bootstrap pareado de b′ entre variantes (O3);
- V1 con la media restada en base **cartesiana** (O4; requiere releer los dumps);
- fracción de KE por componente frente a la edad (O8; relectura);
- S(k) por realización (O7).

## 8. Afirmaciones: se mantienen, se debilitan o se retiran

| Afirmación (origen) | Antes | Después de P2 | Evidencia |
|---|---|---|---|
| ξ₁ mide la escala de C_amp en un campo gaussiano de media cero | No validado | **Se mantiene** (sesgo ≤ 5 %) | §3.1, §3.5 |
| ξ es una **longitud de coherencia** («frente coherente, estela térmica», docstring de producción) | Provisional (E-09) | **Se retira como interpretación directa.** ξ mezcla escala, fracción de energía coherente (B2) y media del anillo (B4); ξ₁ tiene censura en ambos extremos | §3.2–3.4, §3.7 |
| «Onda coherente de longitud λ → ξ ~ λ/2» (docstring, línea 23) | Afirmado en el código | **Se retira:** ξ₁ ≈ 0.29λ | §3.5 |
| ξ_int es una escala integral | Usado en A.1 | **Se debilita mucho:** integra desde 1.125σ, la domina la media del anillo, no es monótono con correlaciones oscilantes | §3.1, §3.4, §3.5, §5.2 |
| La caída de ξ con la edad es pérdida de fase / termalización | No demostrado | **Se debilita más:** un pulso sin decoherencia la reproduce (B6/B6b), y en la MD coincide aproximadamente con la salida de la energía del anillo (exploratorio) | §3.7, §5.3 |
| ξ₁ en el piso (≈ 1–2 vecinos) = «calor» (docstring: «Calor → xi ~ 1-2 distancias interatómicas») | Supuesto del diseño | **Se retira.** El campo tardío de la MD está estructurado (C ≈ −0.3/−0.4 en d ≈ 2σ, \|z\| ≥ 20 frente al ruido); no son velocidades independientes | §7 (O1) |
| τ_th(v) decrece con v (b > 0) | Confirmado como número | **Se mantiene como número** en todas las variantes (b = 0.14–0.36). **No dice nada sobre el mecanismo** | §5.2 |
| b′ ≈ 0 tras normalizar por τ_c (P1) | Provisional (E-06) | **Se debilita:** cierto con la definición de producción, pero las variantes defendibles dan −0.10 a +0.12, con dos en 2.4–2.6σ (3.1σ en el subconjunto sólido). Lo correcto es «no concluyente frente a la definición»; la cota IC95 de P1 subestima la incertidumbre | §5.2, §6.2 |
| Escalón t* ∝ τ_c (P1 §5, exploratorio) | Exploratorio, debilitado | **Se debilita más:** con ξ_int de producción, el nivel de la meseta lo pone la media del anillo, y el escalón coincide con la salida del pulso | §3.4, §5.3 |
| El frente de energía es balístico (E-10) | Confirmado (umbral) | **Se mantiene solo como «aproximadamente lineal en la ventana»:** acelera en 6/7 corridas, su pendiente depende del umbral y de v, y no hay una velocidad común | §6.1 |
| El 15 % es un umbral físico | Implícito | **Se retira:** es una decisión de análisis; con el 30 % el detector falla en 3 corridas | §6 |
| Bochner como prueba de validez de C | Pendiente (A.2) | **No aplicable / no discrimina** con dmax = 15σ | §3.6 |

## 9. Limitaciones, propuestas y decisiones que requieren autorización

### 9.1 Limitaciones de P2
1. Los campos sintéticos son gaussianos (B1–B5) o un toy determinista (B6). Un
   resultado positivo en ellos no garantiza la validez en la MD; uno negativo sí
   muestra un modo de fallo.
2. B6/B6b **no** son un modelo de la MD: c, A(r), el fondo y la forma del pulso son
   arbitrarios (declarados y no ajustados). Solo demuestran que la cinemática basta
   para producir el fenómeno.
3. B6b y el script `paso_pulso` son **post hoc** (adenda 1 y §5.3).
4. Solo el anillo de 25σ cubre edades > 3 τ antes de que el frente llegue al borde.
5. Una trayectoria por velocidad: las σ son intra-trayectoria.
6. Las σ del frente son formales (bins cuantizados, residuos autocorrelacionados).
7. La validación de V0 se desvía del criterio declarado en 3 corridas (§5.1), con un
   efecto despreciable.

### 9.2 Recomendación sobre el observable (no aplicada)
- **No usar ξ (V0) como longitud de coherencia** ni su caída como evidencia de
  termalización.
- Si se conserva una medida espacial, la mínima defendible es **separar
  explícitamente** (i) la energía del anillo, (ii) la fracción axisimétrica (f_axi) o
  la media, y (iii) la escala del resto (V4 o V2 con la media restada). Ninguna de
  ellas, sola, mide «coherencia frente a calor».
- Para la pregunta física (¿pierde fase el campo en el lugar?), el observable natural
  es **temporal**: comparar en un mismo anillo la respuesta con la de un medio lineal
  forzado con la misma fuente (P1 §6, experimento a). Con el dump de 0.25 τ no hay
  resolución para la fase local.
- Pruebas mínimas **sin MD**, por orden:
  1. Nulo de dilución (§7), validado primero en B6 y con el criterio fijado antes.
  2. Caracterizar el campo tardío estructurado (O1): espectro en k y reparto entre
     componentes. ¿Son modos de borde de zona dejados por la dispersión de la red?
     Esto también es lineal.
  3. Bootstrap pareado de b′ entre variantes (O3).

### 9.3 Actualizaciones propuestas (requieren autorización; **no aplicadas**)
- `evidence_matrix.md`:
  - E-09 → «ξ no es una longitud de coherencia (P2)».
  - E-06 → «b′ no concluyente frente a la definición; dispersión sistemática ±0.1».
  - E-07 → «exploratorio; coincide con la salida del pulso».
  - E-10 → «frente aproximadamente lineal, dependiente del umbral; sin velocidad común».
  - Nuevas filas: «docstring λ/2 incorrecta», «el primer cruce censura por la derecha
    (NaN)» y «el campo tras el pulso está estructurado, no es ruido (O1)».
- `decisions.md`: registrar la declaración previa de P2 y su adenda como **D-007**, y
  el resultado como D-008, con la desviación de §5.1.
- Corrección de bajo riesgo en `medir_coherencia_frente_estela.py`: la docstring
  («λ/2», «frente coherente / estela térmica»). Requiere permiso, porque es un archivo
  existente con cambios tuyos sin confirmar.

### 9.4 Decisiones del investigador
1. Aprobar o rechazar la desviación de §5.1 (criterio de validación de V0).
2. Aceptar o no las actualizaciones de §9.3.
3. Decidir si la línea del observable ξ se cierra (y con ella τ_th como medida de
   termalización) o se reformula como en §9.2.
4. Con el resultado de P2, el **experimento lineal forzado** (P1 §6a) pasa a ser la
   prueba más informativa para H1. Las parejas (N, v) (P1 §6b) solo tienen sentido con
   un observable que no sea ξ. Ambos requieren MD y autorización.
5. P3 (constantes elásticas e identificación de modo): sigue siendo necesario para
   interpretar el frente (§6).

## 10. Comandos ejecutados y reproducción

Todos son de solo lectura sobre los datos existentes. No se lanzó LAMMPS y no se
modificó ningún archivo preexistente.

```bash
# extracción (una pasada por trayectoria; ~13 min por corrida, 4 en paralelo)
mkdir -p data/outputs/activo/p2_observables
printf "%s\n" 28.15 10 140 17 56.93 79.03 109 | OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
  xargs -P 4 -I{} sh -c 'nice -n 10 python3 scripts/auxiliar_p2_extraer_campos.py --h0 {} \
  > data/outputs/activo/p2_observables/extraer_h{}.log 2>&1'
# tests sintéticos (tres partes independientes; semilla fija 20261015)
for p in estatico pulso pulso_extra; do
  OMP_NUM_THREADS=1 nice -n 5 python3 -u scripts/auxiliar_p2_sinteticos.py --parte $p \
    --out data/outputs/activo/p2_observables > data/outputs/activo/p2_observables/sinteticos_$p.log 2>&1 &
done; wait
# análisis de los datos reales (variantes, τ_th, Bochner, frente) y figura
OMP_NUM_THREADS=2 python3 -u scripts/auxiliar_p2_analisis_real.py --nboot 100 \
  --fig docs/auditoria/fig_p2_real.png > data/outputs/activo/p2_observables/analisis_real.log 2>&1
# exploratorio: caída de ξ frente a salida de la energía del anillo
python3 scripts/auxiliar_p2_paso_pulso.py > data/outputs/activo/p2_observables/paso_pulso.log
# respuesta a O1: ¿es ruido el campo tras el pulso?
python3 scripts/auxiliar_p2_campo_tardio.py > data/outputs/activo/p2_observables/campo_tardio.log
# figura de los sintéticos
python3 scripts/auxiliar_p2_figura_sinteticos.py --fig docs/auditoria/fig_p2_sinteticos.png
```

Además se ejecutaron pruebas de humo en el scratchpad de la sesión (extracción en
h28.15 con tmax = 3; sintéticos con 3 realizaciones; una realización de B6) y
comprobaciones en línea: los NaN y la censura de ξ₁ en los `.npz` de producción, el
diagnóstico de §5.1 y el ajuste afín de τ_app frente a T.

**Salidas** (no versionadas): `data/outputs/activo/p2_observables/`, con
`campos_h*.npz`, `sinteticos_*.npz` y `analisis_real.npz` más sus logs (13 MB en total).
**Figuras:** `docs/auditoria/fig_p2_real.png` y `docs/auditoria/fig_p2_sinteticos.png`.

**Qué es cálculo, qué es inspección y qué es interpretación:**
- Todas las tablas de §3, §5.1, §5.2 y §6 son **CALCULADO**.
- Las frases «coinciden en el mismo intervalo de edad» (§5.3) y la lectura de las
  figuras son **INSPECCIÓN VISUAL**.
- La lectura de B6 en relación con la MD (§3.7, §8) y las recomendaciones (§9) son
  **INTERPRETACIÓN**.
- El script `paso_pulso`, B6b, los controles de B6, §6.2 y `campo_tardio` (respuesta a
  O1) son **EXPLORATORIOS**.
