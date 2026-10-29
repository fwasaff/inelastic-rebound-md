# P2.1 — Nulo de dilución para ξ₁ y reformulación de la línea ξ/τ_th

**Fecha:** 2026-10-15. **Rama:** `claude/tau-th-censura-20260911` (HEAD `a5900ef`, más
los cambios sin confirmar del investigador, que no se tocaron).
**Declaración previa:** `docs/research/2026-10-15_p2_1_declaracion_previa.md`, escrita
entre las 20:16 y las 20:17 −03, antes de cualquier cálculo. Tiene dos adendas post
hoc, marcadas:
- **1** (20:20): correcciones de diseño.
- **2** (20:49): calibración del ruido de R, propuesta por la revisión adversarial.

Etiquetas: **CALCULADO**, **INSPECCIÓN VISUAL**, **INTERPRETACIÓN**, **EXPLORATORIO**,
**DESVIACIÓN**, **ANALÍTICO** (consecuencia matemática, no un hallazgo numérico).

## 0. Resumen

1. **ξ₁ no ve la pérdida temporal de fase.** Cualquier estadística tomada en un solo
   instante es ciega a ella (ANALÍTICO). En el control E, la correlación temporal cae
   de 1.00 a 0.02 y ξ₁ no cambia (4.55 → 4.58) (CALCULADO).
2. **Con ξ₁ solo**, la dilución con fondo incoherente (B) y un cambio de escala
   simultáneo con la dilución (C′) no se distinguen si no se conoce la evolución de la
   fracción coherente, que es la situación de la MD.
   - Trayectorias: B 4.32 → 3.91 → 2.60 → 1.12; C′ 4.21 → 3.54 → 1.77 → 1.12.
   - **El residuo de forma R(t) de K(d), en valor absoluto, sí los separa** en los
     sintéticos (AUC = 1 en t = 3–4.5, cálculo del revisor). La versión anterior del
     informe decía lo contrario, por normalizar por R_L.
3. **El subrogado de mezcla declarado no pasa su compuerta.**
   - En B, donde el nulo es verdadero, da «dentro» en el 5 % y «más rápido» en el 50 %.
   - Hay dos causas, verificadas por el revisor:
     - la estructura coherente compartida por los dos extremos se suma en amplitud
       (sesgo sistemático);
     - la envolvente mín–máx (≈ 0.1σ) es más estrecha que la fluctuación de ξ₁.
   - Su resultado en la MD («más rápido» en 5 de 7) **no se interpreta**.
4. **La calibración del ruido de R por remuestreo de sectores (adenda 2) tampoco pasa
   la compuerta:** es perfectamente específica (0 de 20 rechazos falsos en B y B′) pero
   no detecta C′ (0 de 10).
   - En la MD, **solo como descriptivo**: en las 7 corridas, la forma de K durante la
     transición sale del cono de dos formas fijas en el 93–100 % de los frames, con
     R_obs = 0.13–0.60 frente a U95 = 0.01–0.12.
   - Con una prueba que no da falsos positivos bajo B, esto indica que **la caída de
     ξ₁ en la MD no es solo dilución de una forma coherente fija**. No identifica qué
     cambia la forma: cambio de escala, salida de la ventana, dispersión lineal o
     residuo no estacionario.
5. **Decisión sobre la línea ξ/τ_th: categoría 3.** Se abandona su interpretación como
   tiempo de termalización o decoherencia y se conservan los resultados descriptivos
   (§7). τ_th **no es identificable** como tiempo de termalización.
   - Ojo: ξ₁ en el piso es una condición **necesaria** (no suficiente) del equilibrio
     local.
   - Dentro de la ventana, la anticorrelación tardía y la anisotropía f_z ≈ 0.8–0.9
     (frente al 1/3 de la equipartición) son **incompatibles** con el equilibrio local.

## 1. Evidencia de partida (de P1 y P2; no se recalculó)

| Hecho | Tipo | Fuente |
|---|---|---|
| ξ₁ = primer cruce de 1/e de C_amp = Σ V_i·V_j / Σ\|V_i\|\|V_j\|, en base local, anillos de 10σ, bins de 0.25σ, piso 1.125, NaN más allá de 15σ | CALCULADO (código) | P2 §1 |
| En campos gaussianos de media cero, ξ₁ recupera la escala de C_amp (±5 %) | CALCULADO | P2 §3.1 |
| Con la escala fija, el ruido baja ξ₁ hasta el piso (f_n ≥ 0.7) | CALCULADO | P2 §3.2 |
| El modo axisimétrico largo (la «media» en base local) domina ξ_int | CALCULADO | P2 §3.4, O4 |
| Tras el pulso, C(d) ≈ −0.3/−0.4 a ~2σ en las 7 corridas (no es ruido) | CALCULADO | P2 §7, O1 |
| La edad depende del umbral del frente y de la recta; b′ se mueve entre −0.03 y +0.09 | CALCULADO, EXPLORATORIO | P2 §6.2 |
| P1: τ_c ∝ ε^(−0.239); b′ compatible con 0 con la definición de producción | CALCULADO | P1 §2, §4 |
| P2 debilita: «b′ ≈ 0 robusto», el escalón t* ∝ τ_c y «ξ = coherencia» | INTERPRETACIÓN revisada | P2 §8 |

## 2. Los nulos y sus alternativas (declarados antes)

Ver la declaración, §2. En resumen:

| Código | Mecanismo | ¿Cambia ξ₁? (predicción) |
|---|---|---|
| A | Dilución de amplitud pura, V = a(t)·S | No (C_amp es homogénea de grado 0) |
| A2 | Superposición de componentes de igual escala con pesos que cambian | No |
| E | Pérdida temporal de fase con espectro espacial fijo | No (ANALÍTICO) |
| **B** | **Dilución relativa:** a(t)·S + N, con N incoherente de potencia fija (blanco) | Sí, hacia el piso |
| B′ | Ídem, con N estructurado (ondas isótropas λ = 4: C negativo a ~2σ, como la MD tardía) | Sí, hacia el ξ₁ de N |
| C | Cambio real de escala (ℓ de 3 a 1) a potencia fija | Sí |
| C′ (adenda 1) | Cambio de escala **con la misma evolución de potencia que B** | Sí |
| D | Salida radial del campo coherente del anillo, sin pérdida de coherencia | Sí (y la ocupación radial cae) |

Herramientas:
- **K(d, t) = ⟨V_i·V_j⟩ por bin** (aditiva para componentes independientes). R(t) es el
  residuo NNLS de su forma frente al cono de las formas extremas {K_pico, K̄_tardío},
  normalizado por ‖K(t)‖².
- **w_eff:** la ocupación radial efectiva del anillo.
- **El subrogado de mezcla:** V_sur = √w·V_pico + √(1 − w)·V_tardío.

## 3. Desviaciones respecto de la declaración

1. **Adenda 1:** B/B′ estaban mal implementados en la primera versión (potencia total
   constante). Se corrigieron al modelo declarado antes de la corrida completa.
2. **Adenda 1:** en C y E la potencia es constante y el subrogado no está definido.
   C sale de la compuerta y se añade **C′**.
3. Las horas de la declaración y de la adenda 1 se escribieron mal la primera vez
   (20:25 y 20:47). Se corrigieron con las marcas de tiempo de los archivos.
4. El panel R(t) de la figura de la MD se regeneró con el eje acotado (R = 0 exacto en
   el frame del pico). Los números no cambiaron.
5. **Adenda 2 (post hoc, tras la revisión):** calibración del ruido de R por remuestreo
   de 8 sectores. Se declaró antes de ejecutarla, con su compuerta y su criterio.
6. **El umbral w_eff ≥ 9** para «ocupación completa» se fijó tras ver los datos.
7. **El criterio declarado de B** («R > 3× ruido con ocupación completa en la
   mayoría») era **ambiguo** y se evaluó primero en una sola lectura (§5.2).

## 4. Resultados sintéticos (CALCULADO; 20 realizaciones por caso, anillo [15, 25], 40 frames cada 0.25 τ)

`data/outputs/activo/p2_1_dilucion/sinteticos.log`. La dispersión entre realizaciones
sintéticas **no** es incertidumbre entre trayectorias de MD.

| Caso | ξ₁ en t = 0, 2, 3, 4, 5, 6, 9.75 (media) | R/R_L en la transición (t = 2–5) | R absoluto, t = 3–4.5 (rango entre realizaciones, revisor) | Subrogado | Lectura |
|---|---|---|---|---|---|
| A | 4.49 (sd 0.33), constante | 0 | 0 | dentro 1.00 | ξ₁ invariante a la amplitud ✓ |
| A2 | 4.63, 4.65, 4.70, 4.66, 4.53, 4.60, 4.62 | 1.0–1.3 | — | dentro 0.65; sin datos 0.35 | ξ₁ constante ✓ |
| **E** | 4.55, 4.55, 4.55, 4.58, 4.58, 4.57, 4.58; **corr_t: 1.00, 1.00, 0.97, 0.71, 0.26, 0.07, 0.02** | (R_L ≈ 0) | ≤ 0.018 | no aplica | ξ₁ ciego a la decoherencia temporal (ANALÍTICO, confirmado) |
| B | 4.32, 4.23, 3.91, 2.60, 1.12, 1.12, 1.12 | 0.0–0.1 | **0.0007–0.039** | **dentro 0.05**; más rápido 0.50; mixto 0.45 | El subrogado falla |
| B′ | 4.61, 4.60, 4.48, 1.83, 1.38, 1.28, 1.25 | 0.0–1.1 | (máx. por realización, mediana 0.026) | dentro 0.65; mixto 0.35 | Piso estructurado ≈ 1.25 |
| C | 4.28, 4.19, 3.82, 2.93, 1.94, 1.63, 1.52 | 17–33 | — | no aplicable | R detecta un cambio de escala a potencia fija |
| **C′** | 4.21, 4.08, 3.54, 1.77, 1.12, 1.12, 1.12 | 0.0–0.4 | **0.011–0.34** (sin solapar con B; AUC = 1.00) | más rápido 0.55; mixto 0.45 | R absoluto separa C′ de B; R/R_L no |
| D | 1.12, 4.06, 4.08, 1.27, 1.12, 1.12, 1.12; w_eff = 7.9, 7.1, 6.7 en el paso | 0.0–0.1 | ~0.06 en t = 4 (≈ 10× B) | más rápido 0.85 | R absoluto > B; w_eff marca la salida |

**Compuerta de la declaración:** B «dentro» 0.05, B′ 0.65 y C′ «más rápido» 0.55 ⇒
**NO PASA**. El contraste del subrogado con la MD queda como descriptivo y no
interpretable.

**Por qué falla el subrogado en B:**
- **(INTERPRETACIÓN verificada.)** En B la estructura coherente S es la misma en
  todos los frames, así que aparece en los dos extremos. La amplitud coherente del
  subrogado es √w·a_k + √(1 − w)·a_l, **mayor** que la correspondiente a la potencia.
  El ξ₁ medido queda «por debajo».
- **(CALCULADO por el revisor.)** Con a_l = 0 en los frames tardíos, el sesgo medio
  pasa de −0.10/−0.25 a −0.05/+0.02 y «más rápido» de 0.50 a 0.00. Pero «dentro»
  queda en 0.65: la envolvente mín–máx (anchura mediana ≈ 0.1σ, con k ∈ {k_pk − 1,
  k_pk} casi idénticos) es más estrecha que la fluctuación de muestreo de ξ₁ en el
  frame medido.
- **El subrogado fallaría la compuerta incluso sin el sesgo.** Con n = 20, la
  compuerta del 70 % tiene una granularidad de ±0.1 (B′ queda a una realización).

**Qué se distingue con cada observable (CALCULADO en los sintéticos):**

| Par de mecanismos | ¿Con ξ₁? | ¿Con R/R_L? | ¿Con R absoluto? | ¿Con w_eff? |
|---|---|---|---|---|
| A, A2 o E frente a B, C o D | Sí | — | — | — |
| E frente a A | **No** (ANALÍTICO) | No | No | No |
| B frente a C (potencia fija) | No | Sí | Sí | No |
| B frente a C′ | **Solo si se conoce f_c(t)** (en t = 4: 2.60 ± 0.36 frente a 1.77 ± 0.17, AUC 0.99, revisor) | **No** | **Sí** (AUC 1.00) | No |
| B frente a D | No | No | Sí (≈ 10×) | **Sí** |
| C′ frente a D | No | No | No probado | Sí |

## 5. Contraste con la MD (DESCRIPTIVO: ninguna compuerta pasó)

### 5.1 Datos y validación

- **Extracción nueva** (`auxiliar_p2_1_extraer_capa.py`, la capa superior completa con
  id): ξ₁ reproduce `XI_X` de producción a ≤ 3.6×10⁻⁸ en 20 de 21 parejas
  corrida–anillo. En h10 [40, 50] la diferencia es 1.9×10⁻³, el mismo átomo de borde
  de P2 §5.1.
- En h79.03, h109 y h140 la capa cambia de átomos entre frames (cráter). El
  emparejamiento por id se verificó sin átomos faltantes en los anillos.
- Solo el anillo [15, 25] tiene frames tardíos (edad ≥ 4 τ).
- La relación de potencias P_pk/P̄_L va de 5 a 15, comparable con ~9 en B (revisor):
  los sintéticos son pertinentes.

### 5.2 Subrogado, R(t) y ocupación

| h0 | Subrogado (no interpretable) | n trans. | R/R_ruido mediana (máx) | R > 3: fracción de todos | Lectura conjunta: R > 3 y w ≥ 9 | Lectura condicional: R > 3 entre w ≥ 9 | Criterio D: R > 1 entre w ≥ 9 | w_eff |
|---|---|---|---|---|---|---|---|---|
| 10 | más rápido (7/8 por debajo) | 8 | 2.3 (5.4) | 0.38 | 0.00 | sin frames llenos | sin frames llenos | 4.4–6.4 |
| 17 | dentro (13/16) | 16 | 6.0 (9.1) | 0.81 | 0.19 | 3/5 | 5/5 | 7.8–9.3 |
| 28.15 | dentro (9/12) | 14 | 2.1 (3.6) | 0.21 | 0.21 | 3/6 | 5/6 | 5.1–9.5 |
| 56.93 | más rápido (8/13) | 15 | 7.8 (13.5) | 0.87 | 0.07 | 1/1 | 1/1 | 5.0–9.1 |
| 79.03 | más rápido (8/14) | 14 | 6.8 (8.6) | 0.86 | 0.29 | 4/4 | 4/4 | 5.5–9.4 |
| 109 | más rápido (5/7) | 15 | 14.9 (22.2) | 0.93 | 0.40 | 6/6 | 6/6 | 6.4–9.7 |
| 140 | más rápido (6/9) | 15 | 14.3 (20.7) | 0.93 | 0.13 | 2/2 | 2/2 | 5.9–9.3 |

(Valores sin redondear, recalculados desde `md_resultados.npz`. La primera versión de
la columna conjunta usaba w_eff redondeado: 0.25, 0.36 y 0.47 en h17, h79.03 y h109.
El umbral w_eff ≥ 9 es post hoc.)

**Lectura:**
- **El criterio declarado de B era ambiguo.**
  - En la lectura **conjunta** (fracción de todos los frames con R > 3 y w ≥ 9) no se
    cumple en ninguna corrida. La ocupación completa solo aparece al final de la
    transición, así que esta lectura casi no puede cumplirse por construcción.
  - En la lectura **condicional** (entre los frames llenos, la mayoría con R > 3) se
    cumple en 5 de 7 (h17, h56.93, h79.03, h109, h140); en h28.15 está empatado y h10
    no tiene frames llenos.
- **El criterio declarado de D** («R > ruido con ocupación completa»), que no se había
  evaluado, **se cumple en las 6 corridas con frames llenos**.
- **Ninguna de estas refutaciones es firme**, porque R_ruido no está calibrado:
  - los propios frames tardíos llegan a R/R_ruido = 3.6–7.3 en h10, h17 y h79.03
    (campo tardío no estacionario);
  - en A2 el 13.5 % de los frames supera 3;
  - y R/R_L no detecta C′ (§4).

### 5.3 Calibración por sectores (adenda 2; DESCRIPTIVO porque la compuerta no pasó)

`data/outputs/activo/p2_1_dilucion/sectores.log`; 500 réplicas.
- **Compuerta (10 realizaciones):**
  - B «compatible» 1.00 (0 % de frames que exceden en todas las realizaciones);
  - B′ «compatible» 1.00 (frames que exceden: 0–12 %);
  - C′ «rechazada» **0.00** (0–12 %).
  - ⇒ **NO PASA**: el test es específico, pero no tiene sensibilidad para C′. Con C′,
    el K tardío es casi nulo y el umbral normalizado por ‖K(t)‖² crece.
- **MD:**

| h0 | n | Frames que exceden U95 | R_obs mediana | U95 mediana |
|---|---|---|---|---|
| 10 | 8 | 1.00 | 0.134 | 0.011 |
| 17 | 16 | 1.00 | 0.286 | 0.019 |
| 28.15 | 14 | 1.00 | 0.376 | 0.028 |
| 56.93 | 15 | 0.93 | 0.531 | 0.085 |
| 79.03 | 14 | 1.00 | 0.461 | 0.061 |
| 109 | 15 | 1.00 | 0.563 | 0.120 |
| 140 | 15 | 1.00 | 0.596 | 0.109 |

La regla mecánica da «B (formas fijas) rechazada» en 7 de 7.

**Lectura (INTERPRETACIÓN, con la limitación de la compuerta):**
- Una prueba que **nunca** rechazó B ni B′ en los sintéticos rechaza en la MD en todos
  los frames de todas las corridas, por un factor 5–12 sobre el umbral.
- Por tanto, la evolución de la forma de K en la MD **no es una mezcla de dos formas
  fijas** dentro del ruido de muestreo por sectores.
- La compuerta no pasó por falta de sensibilidad, no por falsos positivos. Aun así,
  esto queda como **descriptivo**, según lo declarado.
- **Limitación:** el remuestreo por sectores supone sectores aproximadamente
  intercambiables. Un campo con estructura azimutal real (anisotropía de la red
  (001), una bola no esférica) aumentaría R_obs sin que eso sea un cambio de forma
  radial. No se ha comprobado.
- **Qué no dice:** cuál es el cambio de forma. Son compatibles C/C′ (escala), D
  (salida de la ventana, R absoluto ≈ 10× B), la dispersión lineal de la red y un
  residuo no estacionario. **Ninguno de ellos requiere no linealidad.**

### 5.4 Componentes y figura

- **(CALCULADO, rangos corregidos tras O7.)**
  - Durante la transición: f_z = 0.63–0.88 y f_ρ = 0.08–0.32.
  - En los frames tardíos: f_z = 0.79–0.93 y f_ρ = 0.04–0.14.
  - El campo tardío es sobre todo vertical. La equipartición entre componentes daría
    1/3 cada una.
- **(INSPECCIÓN VISUAL, `fig_p2_1_md.png`.)** La caída de ξ₁ ocurre entre el pico de
  potencia del anillo y ~1–2 τ después. R/R_ruido sigue alto (15–22 en h109 y h140)
  cuando ξ₁ ya está en el piso: R ve cambios que ξ₁ no ve.

## 6. Revisión adversarial

La revisión la hizo `revisor-critico` en solo lectura. Reprodujo exactamente el caso B
con su semilla y trabajó con scripts de control en el scratchpad. Verificó 12 cifras;
las tres discrepancias que encontró ya están corregidas.

| # | Objeción | Veredicto del revisor | Respuesta (con evidencia) | Cambio |
|---|---|---|---|---|
| O1 | «R no separa B de C′» es un artefacto de normalizar por R_L; con R absoluto, AUC = 1.00 | No se sostiene | **Aceptada.** Se declaró y ejecutó la calibración por sectores (adenda 2). En la MD, R_obs = 0.13–0.60 frente a U95 = 0.01–0.12; la compuerta falla por sensibilidad en C′ | §0, §4, §5.3 y §7 reescritos |
| O2 | El criterio de B era ambiguo; el de D no se evaluó | No se sostiene «ninguna se refuta» | **Aceptada.** Lectura condicional: B se cumple en 5/7 y D en 6/6. Ninguna es firme sin el ruido calibrado | §5.2 |
| O3 | El diagnóstico del subrogado es correcto pero incompleto | Con matices | **Aceptada** (cálculo a_l = 0 del revisor) | §4 |
| O4 | «ξ no puede medirlo» no implica «τ_th no es X»; ξ₁ en el piso es necesario para el equilibrio local; f_z ≈ 0.8–0.9 frente a 1/3 | Con matices | **Aceptada** | §0 y §7 |
| O5 | El espectro en k no añade información sobre {P, K(d)}; Δk ≈ 0.63 con 10σ; la anticorrelación a 2σ es k ≈ 1.9, zona media, no borde de zona | No se sostiene | **Aceptada** (el revisor tiene razón en los tres puntos) | §8 reescrito |
| O6 | La indistinguibilidad de C′ es en parte de construcción (mismo sigmoide) | Con matices | **Aceptada.** «Indistinguible con ξ₁ si se desconoce f_c(t)» | §0, §4 |
| O7 | Rangos de f_z/f_ρ incorrectos | — | Corregidos | §5.4 |
| O8 | 17–49 frente a 17–33; w_eff redondeado; reproducibilidad dependiente de un diff sin confirmar | — | Corregidos; hashes en §10 | §4, §5.2, §10 |

## 7. Decisión científica

**Categoría 3: abandonar la interpretación de ξ/τ_th como tiempo de termalización o
decoherencia, y conservar solo los resultados descriptivos históricos.**

Razones:
1. **(ANALÍTICO + CALCULADO)** ξ₁ es ciego a la pérdida temporal de fase (E). No puede
   medir decoherencia en el sentido de pérdida de memoria de fase.
2. **(CALCULADO)** Sin conocer la evolución de la fracción coherente, ξ₁ no separa la
   dilución (B) de un cambio de escala simultáneo (C′) ni de la salida de la ventana
   (D). Por eso la **categoría 2** («transición entre componentes coherentes y no
   coherentes») **no se puede defender con ξ₁**. Hace falta al menos la forma de K
   (R absoluto) y la ocupación.
3. La **categoría 1** («escala espacial con limitaciones») solo vale para campos
   estacionarios de media cero sin componente incoherente (P2 B1). El campo de la MD
   durante el paso no cumple esas condiciones.
4. **Identificabilidad.** «ξ no puede medir X» no implica «τ_th no es X»: lo correcto
   es que **τ_th no es identificable como tiempo de termalización**. ξ₁ en el piso es
   **necesario pero no suficiente** para el equilibrio local (en equilibrio canónico
   clásico, C(d ≠ 0) = 0).

**Sobre la relajación física (pregunta distinta, no decidida con ξ):**
- **CALCULADO:** dentro de la ventana (edad ≤ 6 τ, anillo de 15–25σ), el campo tardío
  es **incompatible con el equilibrio local**: hay anticorrelación espacial con
  \|z\| ≥ 20 frente al ruido (P2, E-18) y anisotropía f_z = 0.79–0.93 frente a 1/3.
- No dice nada de lo que ocurre después de la ventana.

**Sobre el mecanismo de la caída de ξ₁ (descriptivo):**
- La dilución pura de una forma fija (B) queda **desfavorecida**: la calibración por
  sectores la rechaza en 7/7 con una prueba sin falsos positivos en B y B′. No es
  concluyente, porque la compuerta no pasó.
- Entre cambio de escala, salida de la ventana, dispersión lineal y residuo no
  estacionario, **el mecanismo no es identificable** con los datos actuales.
- **Ninguna de estas opciones requiere no linealidad.**

**Resultados descriptivos que se conservan:**
- τ_th(v) y b como números del estimador original (reproducibles).
- La coincidencia aproximada de la caída de ξ con la salida de energía del anillo
  (P2 §5.3, exploratorio).
- La estructura y la anisotropía del campo tardío.

## 8. Siguiente experimento mínimo

**(Reescrito tras O5.)** El espectro espacial isótropo en el anillo es el par de Hankel
de K(d) más P, así que **no añade información** sobre {P, K(d)}. Además, con 10σ de
ancho radial la resolución es Δk ≈ 0.63 σ⁻¹, insuficiente para separar ℓ = 3 de ℓ = 2
(máximos en k ≈ 0.24 y 0.35). Por orden:

1. **Sin MD (minutos):** probar si el exceso de R en la MD tiene origen **azimutal**,
   comparando sectores entre sí en un mismo frame. Es la limitación de §5.3, y es lo
   más barato que puede invalidar la lectura «la forma cambia».
2. **Sin MD:** un **modelo lineal de referencia de la forma de K**. Se propaga la
   forma K_pico con una relación de dispersión de la red (calculable a partir de las
   constantes elásticas, P3, o de la curva ω(k) de la red LJ fcc), y se mira si
   reproduce la evolución de K(d, t).
   - Si la reproduce, el cambio de forma es dispersión lineal.
   - Requiere las constantes elásticas o las curvas de dispersión: P3, con un cálculo
     estático que necesita autorización.
3. **Con MD (autorización):** un tramo corto con dump cada ~0.02 τ para el espectro
   **k–ω** del campo del anillo. Es lo único que separa la dispersión lineal (la
   potencia sobre ω(k)) de la redistribución no lineal (potencia fuera de la relación
   de dispersión, ensanchamiento en ω). Con 0.25 τ, ω_Nyquist ≈ 12.6 τ⁻¹: no basta.
   La superficie lineal forzada (P1 §6a) daría la referencia lineal exacta.

La anticorrelación tardía a ~2σ corresponde a k ≈ 1.9 σ⁻¹ (λ ≈ 3.3σ, **zona media**:
≈ 0.67 veces el punto X, π/1.096 ≈ 2.87 σ⁻¹), **no** al borde de zona (corrección O5).

## 9. Actualizaciones propuestas (requieren autorización; **no aplicadas**)

- `decisions.md`:
  - **D-009:** la declaración de P2.1 y sus adendas 1 y 2.
  - **D-010:** el resultado (ninguna compuerta pasó; categoría 3; τ_th no
    identificable como tiempo de termalización; la dilución pura desfavorecida solo
    como descriptivo; mecanismo no identificable).
- `evidence_matrix.md`:
  - E-07 → «la caída de ξ₁ no es solo dilución de una forma fija (descriptivo, P2.1)».
  - E-13 → «dentro de la ventana, incompatible con el equilibrio local: anticorrelación
    y anisotropía f_z ≈ 0.8–0.9».
  - Nuevas filas:
    - «ξ₁ ciego a la decoherencia temporal (ANALÍTICO)»;
    - «el subrogado de mezcla está sesgado con extremos que comparten la estructura»;
    - «la anticorrelación tardía está en k ≈ 1.9 σ⁻¹ (zona media)».
- `docs/bitacora/00_pregunta_activa.md`: proponer como pregunta de trabajo la
  formulación del investigador. Ese archivo tiene cambios sin confirmar: no se toca.

## 10. Comandos ejecutados y reproducción

Todos son de solo lectura sobre los datos existentes. No se lanzó LAMMPS.

```bash
# relectura de la capa superior (id, x, y, v) de las 7 corridas, 4 en paralelo (~3.5 min c/u)
mkdir -p data/outputs/activo/p2_1_dilucion
printf "%s\n" 28.15 10 140 17 56.93 79.03 109 | OMP_NUM_THREADS=1 xargs -P 4 -I{} sh -c \
  'nice -n 10 python3 scripts/auxiliar_p2_1_extraer_capa.py --h0 {} > data/outputs/activo/p2_1_dilucion/extraer_h{}.log 2>&1'
# controles sintéticos, subrogado y compuerta (semillas fijas por caso; ~25 min)
OMP_NUM_THREADS=1 python3 -u scripts/auxiliar_p2_1_sinteticos.py --nreal 20 > data/outputs/activo/p2_1_dilucion/sinteticos.log
# contraste descriptivo con la MD y figura
OMP_NUM_THREADS=2 python3 -u scripts/auxiliar_p2_1_md.py --fig docs/auditoria/fig_p2_1_md.png > data/outputs/activo/p2_1_dilucion/md.log
# adenda 2: calibración del ruido de R por sectores (compuerta + MD)
OMP_NUM_THREADS=2 python3 -u scripts/auxiliar_p2_1_sectores.py --nboot 500 > data/outputs/activo/p2_1_dilucion/sectores.log
```

Además:
- una prueba de humo de los sintéticos con 2 realizaciones (en el scratchpad);
- dos resúmenes en línea de `md.log` y `md_resultados.npz` (§5.2, con y sin redondeo);
- la inspección del diff de `medir_coherencia_frente_estela.py`;
- el cálculo de hashes.

**Reproducibilidad (O8).** `correlacion()` y `xi_de()` se extraen del **árbol de
trabajo**, que tiene cambios sin confirmar del investigador. Esos cambios solo añaden
el guardado de `C_X`; las funciones son idénticas a HEAD. SHA-256 de los archivos
usados:
- `scripts/medir_coherencia_frente_estela.py` (blob git `0085aa0`, HEAD tiene
  `aecb26e`): `4f883204…b5f9`;
- `scripts/ajustar_tau_th_7v_int.py`: `6c14fdc3…fa40`;
- `scripts/ajustar_tau_th_censurado.py`: `a4ff83c5…cd44`;
- `scripts/leer_dump.py`: `0cf89590…f17f`.

**Archivos nuevos:**
- `docs/auditoria/2026-10-15_p2_1_nulo_dilucion.md` y `docs/auditoria/fig_p2_1_md.png`.
- `docs/research/2026-10-15_p2_1_declaracion_previa.md`.
- `scripts/auxiliar_p2_1_extraer_capa.py`, `scripts/auxiliar_p2_1_sinteticos.py`,
  `scripts/auxiliar_p2_1_md.py` y `scripts/auxiliar_p2_1_sectores.py`.
- `data/outputs/activo/p2_1_dilucion/` (146 MB, no versionado).

**Modificados con autorización (D-008):** `docs/research/decisions.md` (D-007 y D-008
añadidas al final) y `docs/research/evidence_matrix.md` (sección «Actualización P2»
añadida; la tabla anterior se conserva). Los dos estaban sin seguimiento. **No se
modificó ningún archivo versionado.**
