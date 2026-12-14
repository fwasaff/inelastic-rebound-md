# P1 — Dependencia temporal de la fuente de impacto

> **Nota 2026-10-29:** las frases «b′ compatible con 0 en todas las variantes» y «se excluye una
> dependencia mayor que ε^(−0.11)» de §4 y §9 quedan **retiradas**: ver §12 y D-009.

**Fecha:** 2026-10-15. **Rama:** `claude/tau-th-censura-20260911` (HEAD `a5900ef`, más
los cambios sin confirmar del investigador, que no se tocaron).
**Declaración previa:** D-003 en `docs/research/decisions.md`, escrita a las 11:18 −03,
**antes** de calcular cualquier duración basada en la fuerza.
**Estado del informe:** análisis del analista; **pendiente de revisión adversarial**
y de la decisión del investigador. Nada de lo que sigue cambia la matriz viva a
CONFIRMADO por sí solo.

Etiquetas: **CONFIRMADO** (calculado aquí y reproducible), **PROVISIONAL**,
**INFERIDO**, **EXPLORATORIO** (elegido tras ver los datos), **DESVIACIÓN** (se
aparta de D-003).

---

## 0. Ficha de trabajo

| Campo | Contenido |
|---|---|
| Pregunta | ¿La dependencia de τ_th con ε persiste tras considerar la duración real del contacto? |
| Hipótesis | H0 (fuente + respuesta lineal), H1 (dependencia residual con la amplitud), H2 (estimador o ventana). Durante el análisis surgió H3 (paso cinemático del pulso), ver §5 |
| Evidencia previa | b = 0.275 ± 0.037 (primer cruce); auditoría §8.2 (duraciones a partir de Uc, ya vistas) |
| Datos | 7 × `bounce.dat`; 7 × `traj.lammpstrj` (solo la ventana del contacto); logs `ajuste_tau_th_7v_int.log`, `ajuste_tau_th_7v_bloques.log`; 7 × `fig_coherencia_Cd.npz` |
| Criterios | D-003, puntos 1–9 |
| Riesgos de sesgo | Duraciones con Uc ya vistas (no ciego); 7 puntos sin réplicas; τ_c y ε colineales por diseño |
| Revisión requerida | `revisor-critico` (adversarial) y `estadistico` (todavía no instalado) |

## 1. Qué contiene `bounce.dat` y qué fuerzas actúan sobre la bola

**De `lammps/in.bounce_cluster` (leído, no de los comentarios):**
- `fix print` cada 20 pasos (Δt = 0.1 τ) escribe `time Zcm Vcmz KB TB VB Uc UF KB3d KS PE_surf`.
  `Vcmz = vcm(ball,z)` (positivo hacia arriba); `Uc` = `compute group/group` bola–superficie (energía, no fuerza).
- Fuerzas sobre los átomos de la bola:
  - pares bola–bola: LJ, rc = 2.5, con shift;
  - pares bola–superficie: tabla `REPULSIVE_LJ` con V = 4r⁻¹², F = 48r⁻¹³ (positiva = repulsiva), r ∈ [0.75, 2.5], **sin shift** (`scripts/gen_tabla_repulsiva.py`);
  - `fix gravity 0.026 vector 0 0 −1` (fuerza m·g hacia −z en cada átomo);
  - `fix wall/reflect zlo` (inactivo: la bola nunca se acerca a zlo);
  - no hay `setforce` sobre la bola durante la dinámica, ni esponja (`sponge` = 0 por defecto).
- Masa 1 por átomo, N = 79 ⇒ M = 79.

**Balance de momento.** Sumando la segunda ley sobre los átomos de la bola, las
fuerzas internas se cancelan por la tercera ley (pares centrales):

  M dV_cm,z/dt = F_c,z − M g   ⇒   **F_rec(t) = M·dVcmz/dt + M·g**

con F_c,z = fuerza vertical neta de la superficie sobre la bola (> 0 = hacia
arriba). Además, como ΔV = (1/M)∫(F_c − Mg)dt **exactamente**, la diferencia
centrada en una malla de 0.1 τ da el **promedio temporal exacto** de F_c en
[t − 0.1, t + 0.1] τ, no su valor instantáneo.

**Signo verificado:** en caída libre (antes del primer Uc > 0), max|F_rec| =
5×10⁻¹⁴ a 5×10⁻¹³ en las 7 corridas (M g = 2.054). Dentro de la ventana de contacto,
F_rec > 0 en todo punto: min F/F_max = 0.010–0.015 en el borde de la ventana del 1 %
e impulso negativo = 0. **CONFIRMADO.**

## 2. Duraciones de la fuente

Ventana principal W: intervalo conexo alrededor del máximo con F_rec > 1 % de F_max
(D-003, punto 2). Duración principal: τ_c = (∫_W F dt)² / ∫_W F² dt.

| h0 | v | F_max | **τ_eff(F)** | FWHM(F) | J/F_max | \|W\| | t_pico − t_imp |
|---|---|---|---|---|---|---|---|
| 10 | 0.597 | 37.9 | **3.575** | 3.003 | 2.565 | 5.2 | −0.6 |
| 17 | 0.849 | 47.6 | **3.202** | 2.270 | 2.352 | 4.8 | −1.0 |
| 28.15 | 1.140 | 71.1 | **2.605** | 1.926 | 1.882 | 4.0 | −0.5 |
| 56.93 | 1.672 | 130.1 | **2.231** | 1.464 | 1.502 | 3.6 | −0.4 |
| 79.03 | 1.986 | 166.4 | **2.032** | 1.312 | 1.379 | 3.2 | −0.4 |
| 109 | 2.346 | 209.0 | **1.902** | 1.203 | 1.308 | 2.9 | −0.4 |
| 140 | 2.667 | 253.8 | **1.780** | 1.127 | 1.214 | 2.6 | −0.4 |

**Sensibilidad de τ_eff a la ventana:** con umbrales del 0.1 %, 1 %, 5 % y una ventana
fija de ±6 τ, τ_eff cambia ≤ 2.4 % (por ejemplo h28.15: 2.622 / 2.605 / 2.543 / 2.624).
τ_eff es casi insensible a la ventana porque pondera por F². **CONFIRMADO.**

**Exponentes en ε** (ln τ_c = c − b_c ln ε; σ por residuos):

| Definición | b_c (7) | b_c (sólido, 4) |
|---|---|---|
| **τ_eff(F)** (principal) | **0.239 ± 0.009** | 0.238 ± 0.024 |
| FWHM(F) | 0.327 ± 0.008 | 0.343 ± 0.015 |
| J/F_max | 0.264 ± 0.014 | 0.270 ± 0.036 |
| \|W\| (1 %) | 0.228 ± 0.017 | 0.188 ± 0.025 |
| τ_eff(F_dir, dump) | 0.245 ± 0.010 | 0.234 ± 0.025 |
| τ_eff(Uc) (auditoría) | 0.262 ± 0.012 | 0.243 ± 0.029 |

La duración de la fuente baja con ε con un exponente de 0.23–0.33, según la
definición. A modo de referencia (INFERIDO): para una ley F ∝ δ^m, τ ∝
v^((1−m)/(1+m)). Hertz (m = 1.5) da ε^(−0.1); el b_c = 0.239 medido corresponde a
m ≈ 2.8, es decir, un contacto que **se endurece con la carga más rápido que el
hertziano** (coherente con la repulsión r⁻¹²). *(Corregido tras la revisión
adversarial O-§2: la versión anterior decía «más blando», al revés.)*

**La forma de la fuente no es estrictamente autosemejante** (figura, panel
superior central). Reescalada por τ_eff, las corridas con v ≥ 1.67 colapsan
(rms ≈ 0.05–0.06 frente a h28.15). h10 y h17 tienen un segundo máximo o una cola
(rms 0.13 y 0.16; fracción del impulso antes del pico: 0.35 y 0.26, frente a
0.46–0.51 en el resto). La fuente no es una familia de un solo parámetro a baja v.
**CONFIRMADO** (cálculo); la causa (¿rebote interno de la bola, segundo contacto?)
queda sin determinar.

## 3. Validación contra la fuerza directa

`scripts/auxiliar_p1_fuerza_directa.py` calcula, para cada frame del dump entre
t − t_imp = −3.5 y +4 τ, F_dir = Σ 48 r⁻¹³ (z_bola − z_sup)/r sobre los pares a menos
de 2.5σ, y Uc_dir = Σ 4 r⁻¹².

### 3.1 Resultados

| h0 | frames | max\|ΔUc\|/Uc_max | max\|F_rec − F_dir\|/F_max | τ_eff(F_dir) | τ_eff(F_rec) (ambos a 0.25 τ) |
|---|---|---|---|---|---|
| 10 | 24 | 4.1e−4 | 0.011 | 3.552 | 3.566 |
| 17 | 26 | 3.7e−4 | 0.030 | 3.212 | 3.221 |
| 28.15 | 27 | 2.9e−4 | 0.070 | 2.615 | 2.630 |
| 56.93 | 28 | 3.6e−4 | **0.109** | 2.235 | 2.261 |
| 79.03 | 28 | 1.5e−4 | **0.147** | 1.998 | 2.044 |
| 109 | 27 | 2.3e−4 | **0.239** | 1.837 | 1.926 |
| 140 | 28 | 8.8e−5 | **0.130** | 1.768 | 1.820 |

- Uc_dir reproduce la columna Uc de `bounce.dat` a ≤ 4×10⁻⁴: se leen bien los
  átomos y el potencial. **CONFIRMADO.**
- En h10 el primer frame del dump empieza con F_dir = 0.075 F_max: el dump comienza
  ya dentro del contacto. Esto no afecta a F_rec, que viene de `bounce.dat`.

### 3.2 DESVIACIÓN respecto de D-003, punto 1(b)

El criterio declarado (diferencia puntual ≤ 10 % del pico) **no se cumple** en
h56.93, h79.03, h109 y h140. Diagnóstico:
- F_rec es, por construcción, el promedio exacto de la fuerza en 0.2 τ (exacto para
  velocity-Verlet). F_dir es un valor instantáneo, muestreado cada 0.25 τ. **No son
  comparables punto a punto.** El residuo F_dir − F_rec tiene media ≈ 0, ningún
  desfase temporal y signo alternante, y su rms crece con v. Esto indica estructura
  rápida real que el promedio suaviza (revisión adversarial, O5).
- Impulso por trapecio de F_dir frente al impulso exacto M ΔV + M g Δt: −0.0 % (h10),
  −4.1 % (h56.93), +9.9 % (h109), +3.4 % (h140). Es compatible con el submuestreo de
  una fuerza con estructura rápida, pero **no demuestra aliasing**.
- Por tanto el criterio puntual estaba **mal planteado**: comparaba un promedio
  temporal con una muestra instantánea submuestreada. Se mantiene F_rec como definición
  principal porque es exacta como promedio temporal y es la única muestreada lo
  bastante fino para integrar F². **Esta decisión es una desviación y debe
  aprobarla el investigador** (roadmap §6, punto 3).
- Mitigación: todas las conclusiones de §4 se repitieron con τ_eff(F_dir) y no
  cambian (b′ difiere en ≤ 0.008).

## 4. τ_th y exponente residual

**τ_th reproducido** con la definición existente:
- `ajustar_tau_th_7v.py` reproduce su log byte a byte (comprobado en la auditoría,
  hoy mismo).
- `ajustar_tau_th_7v_int.py`, re-ejecutado hoy, también reproduce su log de forma idéntica (§8).
- `ajustar_tau_th_7v_bloques.py` no se re-ejecutó (es costoso); sus σ se toman del log.

Los τ_th y sus σ se leen de los logs sin cambios. Mi ajuste ponderado da
b = 0.271 ± 0.037, frente al 0.272–0.275 del proyecto; la diferencia viene del
redondeo a 2 decimales de τ en el log. **CONFIRMADO.**

**Modelo D-003:** ln(τ_th/τ_c) = c − b′ ln ε, ponderado por (σ_τ/τ)².

| τ_th | σ de τ_th | Subconjunto | b (τ_th solo) | **b′ con τ_eff(F)** | IC95 de b′ | χ²/gl con b′ libre / con b′ = 0 |
|---|---|---|---|---|---|---|
| primer cruce | puntos (L=0) | 7 | 0.271 ± 0.037 (7.4σ) | **+0.038 ± 0.037 (1.0σ)** | [−0.03, +0.11] | 2.3/5 · 3.3/6 |
| primer cruce | bloques (L=8) | 7 | 0.277 ± 0.041 | **+0.044 ± 0.041 (1.1σ)** | [−0.04, +0.13] | 0.8/5 · 1.9/6 |
| primer cruce | puntos | sólido 4 | 0.308 ± 0.061 | +0.077 ± 0.061 (1.3σ) | [−0.04, +0.20] | 0.9/2 · 2.5/3 |
| primer cruce | bloques | sólido 4 | 0.306 ± 0.072 | +0.077 ± 0.072 (1.1σ) | [−0.06, +0.22] | 0.2/2 · 1.3/3 |
| integral | puntos | 7 | 0.269 ± 0.066 (4.1σ) | **+0.032 ± 0.066 (0.5σ)** | [−0.10, +0.16] | 1.4/5 · 1.7/6 |
| integral | bloques | 7 | 0.298 ± 0.149 | +0.056 ± 0.149 (0.4σ) | [−0.23, +0.35] | 0.3/5 · 0.4/6 |
| integral | puntos | sólido 4 | 0.194 ± 0.114 | −0.041 ± 0.114 | [−0.26, +0.18] | 0.6/2 · 0.7/3 |
| integral | bloques | sólido 4 | 0.221 ± 0.301 | −0.021 ± 0.301 | [−0.61, +0.57] | 0.2/2 · 0.2/3 |

**Sensibilidad a la definición de τ_c** (primer cruce, puntos, 7 alturas): b′ =
+0.038 (τ_eff), −0.061 (FWHM), +0.017 (J/F_max), +0.052 (|W|), +0.033 (τ_eff de F_dir),
+0.018 (τ_eff de Uc). **Con las 7 alturas, todas las variantes dan |b′|/σ ≤ 1.7.**
La única que pasa de 2σ es |W| en el subconjunto sólido (+0.126 ± 0.061, 2.1σ), una
definición secundaria y la más tosca. b′ es positivo en todas las variantes salvo
FWHM, pero ninguna llega a 2σ con las 7 alturas.

**Potencia limitada (revisión adversarial, O7).** χ²/gl < 1 en todas las filas: las
σ son grandes para la dispersión observada, lo que favorece «compatible con 0». Si
se reescalaran (Birge), el subconjunto sólido del primer cruce quedaría en ~1.9σ.
σ_b′ ignora la incertidumbre de τ_c. **El estimador integral no restringe b′**
(IC95 de ±0.13 a ±0.3): la única cota informativa viene del primer cruce.

**Lectura según la regla declarada (D-003, punto 6):** |b′|/σ < 2 en la definición
principal, en los dos estimadores, con los dos esquemas de σ y en los dos
subconjuntos ⇒ *la dependencia de τ_th con ε es compatible con la de τ_c; no se
detecta dependencia residual con esta resolución.* **Esto no demuestra linealidad**
(§6).

**Tamaño de efecto excluido.** Con el primer cruce, una dependencia residual más
pronunciada que ε^(−0.11) (σ por puntos) o ε^(−0.13) (por bloques) queda fuera del
IC95. Con el estimador integral solo se excluye una mayor que ε^(−0.16) / ε^(−0.35).
La predicción de turbulencia de ondas débil citada en la bitácora (ε^(−1)) sí quedaría
excluida como término residual, **si** el modelo de potencias es adecuado.

**τ_th/τ_c casi constante:** primer cruce 0.68, 0.77, 0.68, 0.58, 0.60, 0.60, 0.66
(CV 0.10, frente a 0.36 de τ_th); integral 1.14, 1.47, 1.30, 1.30, 1.25, 1.11, 1.16
(CV 0.10, frente a 0.32).

**Residuos más allá de la ley de potencias:** la correlación de los residuos de
ln τ_th y ln τ_c es r = +0.68 (primer cruce) y +0.71 (integral). Con n = 7, y con los
residuos de τ_c ≤ 0.04 en log, eso depende casi por entero de h17 (+0.15 y +0.04): la
corrida con la fuente más larga para su v (forma con cola) también tiene el τ_th más
largo para su v. Es coherente con H0/H3, pero **es un solo punto**.

## 5. Colapso temporal

**Inspección visual (declarada en D-003, punto 8).** En `docs/auditoria/fig_p1_escala_fuente.png`
(paneles inferiores), ξ frente a edad/τ_c colapsa mejor que frente a la edad sin
reescalar. **Con el estimador integral**, ξ se mantiene en una meseta y cae, en una
transición más estrecha que el muestreo de 0.25 τ, cerca de edad/τ_c ≈ 1. El escalón
gana a la exponencial por AIC en las 7 alturas (ΔAIC +20 a +42; revisión O2). **Con
el primer cruce no es así:** la exponencial ajusta mejor en 4 de 7 alturas.

**Métrica de escalón — EXPLORATORIA (post hoc, no declarada).** Ajusté un escalón
ξ = hi/lo con un salto en t*:

| Estimador | t* [τ] | t*/τ_c | CV(t*) | CV(t*/τ_c) |
|---|---|---|---|---|
| primer cruce | 3.12 2.82 2.11 1.33 1.23 1.42 1.32 | 0.87 0.88 0.81 0.60 0.61 0.75 0.74 | 0.41 | 0.15 |
| integral | 3.76 3.07 2.73 2.33 2.19 1.87 2.01 | **1.05 0.96 1.05 1.05 1.08 0.98 1.13** | 0.26 | **0.054** |

Con el estimador integral, t* es **proporcional** a τ_eff en las 7 alturas (cociente
0.96–1.13; el ±0.06 es la dispersión entre corridas, no una incertidumbre). La
proporcionalidad se mantiene anillo por anillo (r = 25: 0.93–1.05).

**Lo que la revisión adversarial (O1) dejó en pie y lo que no:**
- **No es específico de τ_c.** Reemplazar τ_c por v^−0.48 (su potencia equivalente)
  da CV 0.045; v^−0.5, 0.052; cualquier secuencia monótona con los mismos extremos
  logra CV ≤ 0.054 el 4.4 % de las veces. El resultado es «t* ∝ algo que va como
  v^−0.45», y τ_c es **una** de esas cantidades.
- **El coeficiente ≈ 1 no tiene contenido físico.** Depende de la definición de τ_c
  (t*/FWHM = 1.52, t*/(J/F_max) = 1.49, t*/|W| = 0.68) y del origen de la edad
  (±0.5 τ lo mueve de 0.83 a 1.26).
- **Depende de la recta del frente, que cambia con v.** Con una recta común a las 7
  corridas, el CV sube a 0.095 y t*/τ_c deriva de 0.87 a 1.18, creciendo con v.

**Interpretación (INFERIDO, debilitada).** H3 (la caída de ξ marca el fin del paso
del pulso por el anillo, no una relajación de fase en el lugar) sigue siendo
compatible con los datos, pero este análisis no la distingue de otras explicaciones.

**Prueba que la discrimina (P2, sin MD):** re-calcular la edad con otro umbral del
frente y con una recta común, y aplicar el estimador a un pulso sintético de
duración conocida que atraviesa el anillo. Además, la meseta del primer cruce es
bimodal a edad temprana (ξ₀ alto o bajo según la altura), sin explicación.

## 6. Qué no puede decidir P1 (declarado de antemano en D-003, punto 9)

1. **Colinealidad por diseño.** En las 7 corridas, τ_c, ε, F_max y el grado de
   degradación de la bola son funciones monótonas de v. Normalizar por τ_c equivale
   a restar su exponente: **cualquier** mecanismo con dependencia ∝ ε^(−0.24)
   (también uno anarmónico) daría b′ ≈ 0. P1 compara exponentes y formas; **no
   separa causas**.
2. **H0 no implica exactamente τ_th ∝ τ_c.** C_amp es invariante ante el reescalado
   de la amplitud de v, así que en un medio lineal ξ(edad) **no depende de la
   magnitud** de la carga, pero sí de su forma temporal **y de su distribución
   espacial** (la huella crece con v: revisión O4). Además, la red es dispersiva: tiene sus propias escalas
   temporales (ω_D⁻¹ ≈ 0.03 τ, tiempo de tránsito del anillo ≈ 1.7 τ), de modo que
   H0 predice τ_th = τ_c·φ(τ_c/τ_red) y no una proporcionalidad estricta. Por eso
   b′ = 0 no es necesario ni suficiente para H0.
3. **H1 no está descartada:** solo se acota su tamaño dentro del modelo de potencias (§4).
4. **Sin réplicas:** las σ son intra-trayectoria (1 trayectoria por v).

**Experimento mínimo que rompe la colinealidad** (requiere autorización, no
ejecutado):
- (a) **Superficie lineal forzada:** la misma losa con un potencial armónico (o
  amplitudes ×10⁻³), sin bola, con las fuerzas **por átomo de la huella** f_k(t)
  aplicadas como carga externa. Requiere guardar f_k(t) en cada paso durante el
  contacto: el dump a 0.25 τ no basta (revisión O4). Da la predicción de H0 para
  cada v con el mismo estimador.
- (b) **Separar τ_c de la amplitud local:** a la misma v, cambiar N cambia el
  impulso y F_max (revisión O3), así que no fija la amplitud. Hace falta una malla
  N × v (N = 55, 79, 87 ya pre-minimizados) y elegir **parejas con igual F_max (o
  igual deformación pico) y distinto τ_c**. F_max se puede estimar primero desde
  corridas existentes de `terminado/`, sin MD.

Si a amplitud local fija τ_th sigue a τ_c (b), y la simulación lineal (a) reproduce
τ_th(v), H1 no tiene señal en este observable.

## 7. Regímenes de la bola

Por separado (D-003, punto 7):
- **Sólido {10, 17, 28.15, 56.93}:** b′ = +0.077 ± 0.061 (primer cruce) y
  −0.041 ± 0.114 (integral). Compatible con 0. Brazo de palanca ×2.8 en v.
- **Degradado {79.03, 109, 140}:** sin ajuste propio (3 puntos). Descriptivamente,
  τ_th/τ_c = 0.60, 0.60, 0.66 (primer cruce) y 1.25, 1.11, 1.16 (integral), dentro
  del rango del régimen sólido. La fuente reescalada de estas corridas tiene la
  misma forma que la de h28.15/h56.93 (rms ≈ 0.05). **No se observa cambio de régimen
  en τ_th/τ_c**, aunque la bola sí cambia de estado (B.4).

## 8. Comandos ejecutados (todos de solo lectura sobre los datos)

```bash
# validación de la fuerza directa (prueba corta y luego las 7 alturas, 4 en paralelo)
python3 scripts/auxiliar_p1_fuerza_directa.py --h0 140 --tmin -0.6 --tmax 0.1 --outdir <scratchpad>/prueba
printf "%s\n" 10 17 28.15 56.93 79.03 109 140 | xargs -P 4 -I{} sh -c \
  'nice -n 10 python3 scripts/auxiliar_p1_fuerza_directa.py --h0 {} > data/outputs/activo/p1_escala_fuente/fuerza_directa_h{}.log 2>&1'
# análisis principal (escribe la figura y el resumen)
python3 scripts/auxiliar_p1_escala_fuente.py --fig docs/auditoria/fig_p1_escala_fuente.png \
  > data/outputs/activo/p1_escala_fuente/p1_resumen.log
# comprobación de impulsos (en línea, ver §3.2) y reproducción del ajuste integral
python3 scripts/ajustar_tau_th_7v_int.py   # diff contra data/outputs/activo/ajuste_tau_th_7v_int.log
```

Salidas: `data/outputs/activo/p1_escala_fuente/{fuerza_directa_h*.npz, fuerza_directa_h*.log, p1_resumen.log}`
(no versionadas) y `docs/auditoria/fig_p1_escala_fuente.png`.
**Resultado del diff de `ajustar_tau_th_7v_int.py`:** salida **idéntica** a
`data/outputs/activo/ajuste_tau_th_7v_int.log` (ignorando el aviso de Axes3D de
matplotlib). **CONFIRMADO.**

## 9. Conclusiones provisionales

1. **CONFIRMADO:** F_rec = M dVcmz/dt + M g es la fuerza de contacto vertical
   promediada en 0.2 τ (derivación + caída libre + impulso). La duración efectiva de
   la fuente baja como ε^(−0.239 ± 0.009), robusta a la ventana.
2. **CONFIRMADO (cálculo), PROVISIONAL (lectura):** tras normalizar por τ_c, el
   exponente residual b′ es compatible con cero en todas las variantes declaradas
   (|b′| ≤ 1.3σ en la definición principal), con IC95 superior de +0.11 a +0.35 según
   el estimador y el esquema de σ.
3. **EXPLORATORIO, debilitado por la revisión:** con el estimador integral, el
   instante de caída de ξ es proporcional a τ_c en las 7 alturas y tiene forma de
   escalón. Pero cualquier cantidad ∝ v^−0.45 da la misma proporcionalidad, el
   coeficiente depende de definiciones y la recta del frente introduce una deriva.
   Con el primer cruce, la exponencial es mejor en 4 de 7 alturas.
4. **Explicaciones compatibles con la evidencia:** H0 y H3 (paso cinemático de un
   pulso cuya duración fija la fuente) explican los datos sin términos extra, pero
   P1 no las distingue de otras cantidades que escalen igual con v. H1
   (anarmonicidad) **no está descartada**: queda acotada en tamaño y es
   indistinguible por diseño mientras τ_c y ε sean colineales. H2 sigue abierta (el
   escalón sugiere que el exponencial y su τ son una parametrización inadecuada).
5. **Lo que no se puede afirmar:** que la respuesta sea lineal, que no haya
   anarmonicidad, o que τ_th sea un tiempo de termalización.

**Recomendación:** pasar a P2 (validar ξ con un pulso sintético que atraviesa el
anillo, que es exactamente la prueba de H3) antes de cualquier MD. Mantener b > 0 fuera de
cualquier texto como «evidencia de H1».

## 10. Revisión adversarial (`revisor-critico`, 2026-10-15)

El agente trabajó en solo lectura; sus scripts de control están en el scratchpad de
la sesión, fuera del repositorio. Veredictos:

1. **F_rec:** se sostiene; el diagnóstico de «aliasing» se sostiene con matices
   (plausible, no demostrado).
2. **b′ ≈ 0:** se sostiene. El ajuste no es circular, la lectura de los logs está
   verificada y la reproducción es byte a byte. Matiz: el estimador integral no es
   informativo.
3. **Escalón:** se sostiene con matices fuertes. La proporcionalidad es robusta por
   anillo; el coeficiente ≈ 1 y la especificidad de τ_c no se sostienen.
4. **Colinealidad y experimento:** se sostiene con matices (amplitud local y huella).

Además: los controles de §1 son más débiles de lo que parecen. La caída libre no
prueba M ni el signo; M la valida el impulso (−0.2 % en h10). «F > 0 en W» es
tautológico, porque W se define por F > 1 %. Y la prioridad de D-003 descansa en las
fechas de modificación de archivos sin versionar (decisions.md 11:18:14; primer
`.npz` 11:19:35; script de análisis 11:21:28), lo que no es una prueba: el
investigador debería confirmar D-003 en un commit.

Todas las frases señaladas se corrigieron en este informe; las correcciones se
marcan en el texto o se citan como «revisión O#».

## 11. Pendiente
- Decisión del investigador sobre la desviación de §3.2.
- σ de τ_c: solo se evaluó por sensibilidad de definición y ventana, no por
  propagación formal.
- Explicar la forma con cola de h10/h17 (¿segundo contacto, oscilación interna de la bola?).
- La bimodalidad de ξ₀ en el primer cruce.


## 12. Adenda 2026-10-29 — malla de definiciones y revisión adversarial

Revisión de `revisor-critico` (2026-10-29): el cálculo de P1 se reproduce idéntico; las
objeciones van contra la lectura (17 bloqueante; 18–21 importantes; 22–23 menores).

**Malla declarada** (`docs/protocolo/2026-10-29_p1_malla_declaracion_previa.md`): 5
definiciones de τ_c × 12 conjuntos de τ_th (estimador × umbral u × ancho del anillo) = 60
celdas. Resultado (`resultados/superficie/malla_b_prima.log`): b′ ∈ [−0.053, +0.156], dos
celdas con z ≥ 3 (primer cruce, u = 0.20, τ_spec), estimador integral ≤ 1.2σ.

**Conclusión corregida:**
- «b′ no determinado» (regla escrita antes: alguna celda con |z| ≥ 3).
- Se mantiene: b′ (máx. 0.156) queda lejos de b ≈ 0.27, de modo que la duración de la
  fuente explica una parte grande del acortamiento y b > 0 no es evidencia de
  anarmonicidad.
- No se mantiene: «τ_th/τ_c no depende de la energía».
- Corrección de cómo se cuenta (obj. 18): la definición principal de τ_c se eligió
  conociendo su análogo en Uc (exponentes 0.26/0.24/0.43 ya vistos en la auditoría).
- Corrección de redacción (obj. 21): el escalón t* ≈ τ_c no es un «colapso» en sentido de
  evidencia; un pulso sin decoherencia lo produce.
- La duración de contacto es una escala de envolvente; FWHM y t_pico están mal
  condicionados porque la fuerza tiene submáximos (obj. 20).

**Lo que decidiría la pregunta:** superficie lineal forzada o parejas (N, v) con igual
F_max (§6), ambas con MD y sujetas a D-004/D-008.5. Un surrogate lineal (Lamb) forzado con
F_rec no requiere MD, pero sí las constantes elásticas (P3, pendiente de autorización).
