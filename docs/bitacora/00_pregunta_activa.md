# Pregunta activa

> Este archivo tiene UNA pregunta. Si hay dos, una de las dos es un desvío.
> Se actualiza cuando la pregunta se responde o cuando Gonzalo cambia el rumbo.

**Última actualización:** 2026-12-17 (ver «Estado — 2026-12-17»: K1 identifica la Rayleigh; K2 y
F1 dicen que la onda no termaliza en la escala del rebote: hay un umbral de amplitud por encima
de todo impacto real; el calor del sustrato lo deja el contacto. Propuesta: cerrar la línea o
correr F1b con T > 0).
Anterior: 2026-12-15 (ver «Estado — 2026-12-15»: la línea B vuelve a ser la
prioridad; la pregunta no cambia; la forma operativa pasa a buscarse con técnicas estándar de la
literatura —dispersión k–ω y densidad espectral de energía— sobre los dumps existentes).
Anterior: 2026-10-29 (ver «Estado — 2026-10-29»: la lectura de b > 0 como
anarmonicidad **no se sostiene**; lo que sigue es el estado del 2026-10-12, conservado
como registro). 2026-10-12 (7 velocidades, v ×4.5: b = 0.275 ± 0.037,
modelo declarado antes de los datos; con ξ integral b = 0.27 ± 0.07 (4 σ), la
regla de decisión se cumple por poco con barras por bloques (b/σ ≈ 3.1; primer
cruce ≈ 7 σ); B.4: la bola ya se degrada desde v≈1.99; con bola sólida (v ≤ 1.67)
b sigue ~0.2–0.3 pero el integral da solo 1–2 σ. Pendiente Bochner. Ver
"Estado — 2026-10-12". Lo que sigue es el estado del 2026-09-11:
τ_th ajustado por fin, con controles.
Pendiente τ_th(v) = −0.53 ± 0.69 → dirección de H1 pero NO significativa.
**Potencia del test = 28 %**: el resultado plano no es evidencia de H0, es falta
de resolución. Cuello de botella identificado: el punto de v = 1.14.)

---

## La pregunta

**¿La energía que entra a la superficie es sonido coherente o calor, y dónde
está la frontera entre ambos?**

Mandato de Gonzalo tras la reunión de julio 2026: *estudiar la superficie, la
onda de sonido y el calor*. Su hipótesis explícita: **frente coherente, estela
térmica**.

**H1 (Gonzalo).** La energía entregada a la superficie se separa en un frente
balístico que conserva coherencia mecánica y una estela que termaliza detrás,
con una constante de tiempo τ_th del orden del tiempo de dispersión fonónico.
La firma que la hace falsable: **τ_th se acorta al aumentar la velocidad de
impacto**, porque la anarmonicidad escala con la amplitud.

**H0 (la nula que hay que batir).** No hay termalización en la ventana: todo es
transitorio elástico lineal + campo difuso tipo Weaver. τ_th es **independiente
de la velocidad de impacto**.

**El discriminador es τ_th(v), no el valor de τ_th en una corrida.**

### Forma operativa — EN DISPUTA

Han caído dos candidatos en dos semanas:

- **η** (anisotropía radial). Refutado por medición el 2026-08-09: mide
  polarización, no coherencia. Correlaciona a 0.9989 con la predicción de una
  onda 100% coherente que tenga la ρ_a medida. Cerrado.
- **χ = E_coh/(E_coh+E_term)** (descomposición de MD de choque). Medido el
  2026-08-09: **no converge**. Varía un factor 4.4 según el tamaño de celda,
  monótonamente y sin plateau. No es un número.

- **C(d) = ⟨v̂_i·v̂_j⟩** (correlación de dirección). El decaimiento
  τ ≈ 0.25 τ que dio el 2026-08-09 **está retirado el mismo día**: era ceguera a
  la amplitud. Ver objeción 8, cerrada abajo.

Candidato vivo: **C_amp(d) = Σ(v_i·v_j)/Σ(|v_i||v_j|)**, que pesa por amplitud y
sigue acotada en [−1,1] (Cauchy-Schwarz término a término). Es el único
estimador que ha sobrevivido a su propia objeción. Con él, en esta corrida:
**ξ = 2.12 σ** (~2 vecinos), C ≈ 0 más allá de 4 σ, y plano en el tiempo.

## Estado — 2026-12-17

**Respuesta provisional a la pregunta: sonido coherente; la frontera con el calor la fija el
contacto, no la propagación.**

- **K1 (D-018, sin MD nueva):** dispersión k–ω de la capa superior. La onda dominante es Rayleigh
  (7/7 en [110] a 0.97 c_R; 5/7 en [100], cresta lenta por dispersión de red). Objeción 8 cerrada.
- **K2 (D-019, sin MD nueva):** energía por modo de la losa entera en el tiempo. NO CONCLUYENTE
  por la regla; la fracción de alta frecuencia la fija el contacto (f_hi 0.0001 → 0.10 de
  v = 0.55 a 2.66, equipartición 0.5) y no se mueve en ~15 τ.
- **F1 (D-020, MD nueva autorizada el 2026-12-16):** un modo de Rayleigh plano sin bola ni bordes
  (losa periódica 24×24×40), 500 τ, con ε = deformación superficial. Amplitudes de impacto real
  medidas en los dumps (F0.1): ε = 0.003–0.027. Resultado:
  - ε ≤ 0.027: f_inc (energía fuera de la familia coherente de k₀) queda en la semilla (1e-4)
    en 500 τ, en [100] y [110]. Solo hay armónicos coherentes (hasta 9 %).
  - ε = 0.060: inestabilidad tras ~150–250 τ; f_inc = 0.28 ([100]) y 0.033 ([110]).
  - R2 «APOYA H1» por la regla, pero es un UMBRAL entre 0.027 y 0.060, no una ley τ ∝ ε^(−p).
    R3: «IRRELEVANTE EN EL REBOTE» (τ_imp > 1.5e4 τ en [100], > 6.9e3 τ en [110]).
  - C1 (caja 36×36) no converge cerca del umbral (f(500) ×0.72): el retardo de la inestabilidad
    depende de la caja; no afecta a ε ≤ 0.027.

**Qué se puede decir a Gonzalo.** La onda existe y es Rayleigh. A T = 0 no se convierte en calor
mientras se propaga: su amplitud está por debajo del umbral anarmónico en todo impacto real (y
baja más al abrirse). La parte «térmica» del sustrato es la de alta frecuencia que emite el
contacto, y crece con v. **No se puede decir:** que la losa a temperatura finita se comporte
igual (el umbral puede bajar), ni que no haya conversión en una losa sin caja periódica.

**Lo que queda (decisión de Gonzalo):** cerrar la línea con esta respuesta, o F1b (T = 0.05,
3 réplicas, ~6 h) para ver si la temperatura baja el umbral. F2 (esponja, ~100 τ de ventana) y F3
(réplicas a T > 0) quedan como opcionales en el plan.

## Estado — 2026-12-15

**Prioridad.** Felipe retoma la línea B (2026-12-15): es lo que pidió Gonzalo. La línea A
(partición de la energía, `borrador_v4.tex`) sigue en paralelo, pero no es la pregunta activa.
**La pregunta no cambia;** lo que sigue abierto es su forma operativa.

**Qué cambió desde el 10-29 que toca a la línea B**
- **Velocidades de onda (D-010), cristal anisótropo, no promedio isótropo:** c_L[100] = 9.534,
  c_T[100] = 7.194, c_R(001)[100] = 5.258 σ/τ (anisotropía 2.64). El frente de energía medido
  (5.66–6.20) queda entre c_R y c_T (1.08–1.18 c_R) y crece con v: no demuestra Rayleigh. El
  c_L = 8.28 que usan 6 scripts NO está verificado.
- **Eco vertical (D-011):** el pico de KE baja a 5.4–7.2 σ/τ, ni c_L ni 8.28; el filtro lateral
  deja todos los puntos de ajuste antes de 9.05 τ, así que el eco no mueve b.
- **Losa finita (D-012, D-013):** la 8×8×6 subestima α_surf en 28–47 %; criterio de Wu
  (N_e = T_c/T₁) para decidir si una losa es semiespacio.
- **Hunter (D-013, D-014):** la radiación de contacto puntual con la fuerza medida cada paso NO
  predice α_surf (×10 de más con el espectro completo a v = 2; ×1.3–2 de menos en ω ≤ c_L/a).
  El contacto no es hertziano (F_max ∝ v^1.59) y a v ≳ 1.7 la fuerza se rompe en picos de
  < 1 τ: el espectro de la fuente llega cerca de la frecuencia máxima de la red.
- **La fuente depende de la orientación (D-016):** ⟨α_surf⟩ por orientación va de 0.12 a 0.40;
  la orientación canónica (redes alineadas) es la más elástica. **Todas las corridas de la
  línea B (`ondas_N79_profunda_*`) usan la orientación canónica.** Que b′ (lo que queda tras
  descontar la fuente) dependa de la orientación no está estudiado.

**Por qué los estimadores caían (lectura con la literatura, 2026-12-15).** η medía polarización;
χ usaba promedio espacial por celdas, y la literatura define «coherente» como el promedio sobre
réplicas (con la losa a T = 0 todo es determinista y esa separación no existe); ξ mezclaba
coherencia espacial con escala (Latour 2017 separa coherencia espacial y temporal). Ninguno
es un estimador estándar del área.

**Técnicas estándar que no usamos** (fichas pendientes en
`docs/literatura/lecturas_frontera_sonido_calor.md`):
1. **Dispersión k–ω de la superficie** (FFT 2D de u_z(x, y, t) en la capa superior): identifica
   el modo (rama de Rayleigh lineal bajo c_T, ramas de Lamb si es placa, pseudo-onda superficial
   en direcciones de cúspide; Maznev 2003, Tamura 1994, Shugaev 2020). Cierra la objeción 8.
2. **Densidad espectral de energía (SED, forma Φ de Larkin 2013, validada en argón LJ) y
   temperatura espectral de fonones (Feng 2017)**, resueltas en el tiempo: fracción de la
   energía de la losa en ramas acústicas de k pequeño frente a la repartida por la zona de
   Brillouin. **Candidata a forma operativa** de «frente coherente / estela térmica».
3. **Flujo de energía P/S/Rayleigh** a través de semiesferas, contra Miller–Pursey (7/26/67 %).
4. **Réplicas con la losa a T > 0:** coherente = ⟨u⟩ sobre réplicas, incoherente = fluctuación.
   Requiere MD.
5. **Paquete de onda de amplitud controlada** (Schelling 2002): prueba de H1 (τ_th baja con la
   amplitud por anarmonicidad) sin el confundidor de la fuente que dejó b′ indeterminado
   (P1, D-009). Requiere MD.

**Datos disponibles para 1–3 sin MD nueva:** `data/outputs/activo/ondas_N79_profunda_h{10,17,
28.15,56.93,79.03,109,140}_zfull/traj.lammpstrj` (losa 80×80×40 celdas ≈ 124×124×62 σ,
~1.04 M átomos, dump cada 0.25 τ → ω máx resoluble ≈ 12.6 τ⁻¹ (la red llega a ≈ 27 τ⁻¹: la
parte alta de la SED queda solapada), ~70 cuadros ≈ 17 τ; x y z vx vy vz ke pe por átomo).

**Siguiente paso.** Declaración previa del análisis k–ω (y luego SED) sobre esos dumps, con la
regla de identificación escrita antes: qué pendiente y qué rama cuentan como Rayleigh, placa
o volumen, y cómo se reporta la anisotropía. Ninguna MD nueva sin autorización (D-004).

## Estado — 2026-10-29

**b = 0.275 sigue siendo un número firme; su interpretación como anarmonicidad no se
sostiene, y b′ (lo que queda tras descontar la fuente) está sin determinar.**

Lo que pasó desde el 10-12, en orden:
- **Auditoría integral (10-15)**, `docs/auditoria/2026-10-15_matriz_resultados.md`. Confirmado:
  conservación de energía en las 7 corridas, frente balístico (c = 5.7–6.2 σ/τ), el
  número b. No sostenido o no demostrado: anarmonicidad, termalización, onda de Rayleigh
  (régimen de placa), el eco de fondo «a 10.5–14 τ» (artefacto del estimador).
- **P1 (10-15)**: la envolvente de la fuente se acorta como ε^(−0.24 ± 0.03) con cualquier
  medida de envolvente; es del mismo tamaño que b.
- **P2 y D-008 (10-15)**: ξ no es una longitud de coherencia (confunde escala con fracción
  coherente); **se retira la interpretación de τ_th como tiempo de termalización**. Los
  números históricos se mantienen como resultados del estimador original.
- **Revisión adversarial de P1 (10-29)**: objeciones 17–23 (abajo).
- **Malla de definiciones (10-29, D-009)**: 60 celdas, regla escrita antes. Resultado:
  **b′ no determinado** (rango −0.05…+0.16; 2 celdas con z ≥ 3, del primer cruce con
  u = 0.20; el estimador integral no pasa de 1.2σ). Ninguna celda se acerca a b.

**Qué se puede decir a Gonzalo hoy.** El acortamiento de τ_th con la energía es del
mismo tamaño que el de la duración del contacto; con un solo barrido en v ambas cosas no
se separan, así que b > 0 no apoya H1 ni la contradice. Un residuo positivo de hasta
~0.15 no se descarta. **No se puede decir:** «τ_th/τ_c no depende de la energía», ni que
la superficie termaliza, ni que ξ mida coherencia.

**Lo que lo decidiría** (todo requiere decisión del investigador):
- Surrogate lineal (Lamb) forzado con F_rec: sin MD, pero necesita C11, C12, C44 (P3).
- Parejas (N, v) con igual F_max, o superficie lineal forzada: requieren MD (D-004, D-008.5).

### Objeciones nuevas (revisor-critico, 2026-10-29)

- **17 — CERRADA por la malla (D-009).** b′ depende de la definición de τ_c, el umbral y el
  ancho; ahora «no determinado».
- **18 — REGISTRADA.** D-003 no era ciega: la definición principal de τ_c se eligió
  conociendo su análogo en Uc.
- **19 — REGISTRADA.** La regla 6 de D-003 era asimétrica; la malla usó |z| (simétrica).
- **20 — REGISTRADA.** La duración de contacto es una escala de envolvente; FWHM y t_pico
  están mal condicionados (la fuerza tiene submáximos).
- **21 — ABIERTA, de redacción.** El «colapso» en edad/τ_c no discrimina; no llamarlo
  evidencia.
- **22 — ABIERTA.** La desviación D-003 1(b) no está aprobada ni rechazada.
- **23 — PARCIAL.** La prioridad de D-003 no es verificable por terceros (se commiteó junto
  con los resultados, y la reorganización del 10-28 reescribió los mtimes). La malla
  registró el hash de su declaración antes de correr.

### Otras líneas (no son la pregunta activa)
- **Manuscrito RBEF**: ronda 3 de arbitraje simulado y verificación numérica hechas el
  10-28. No está listo para enviar (resumen y Sec. IV con cifras de una sola orientación,
  Tabla II con ventana distinta de la declarada, h₁/h* = 0.96 sin sostén). **No consta si
  Gonzalo pidió enviarlo**; hasta saberlo no es prioridad.
- **Repo reorganizado (10-28)**: ver `docs/README.md` y `docs/MAPA_RUTAS.md`.

## Estado — 2026-10-12

**El test declarado el 2026-10-11 dio b = +0.275 ± 0.037 (7.5 σ) con 7 velocidades.
Medido, pendiente de robustez al estimador: NO se da por cerrado.**

Cuatro corridas nuevas (pipeline nocturno, `scripts/run_noche_pipeline.sh`, 4 × losa
profunda Nz=40, margen 20, dump sin recorte; todas rc=0, ~7.5 GB c/u). Análisis:
`scripts/analizar_batch_nuevo.sh` (eco de fondo + coherencia) y
`scripts/ajustar_tau_th_7v.py`. Salida: `data/outputs/activo/ajuste_tau_th_7v.log`.
Ventana limpia del eco vertical ≈ 13.85 τ en las corridas revisadas (h10, h109).

| h0 | v_imp | τ_th [τ] (Tobit) | T_eff apogeo |
|---|---|---|---|
| 10 | 0.597 | 2.43 ± 0.21 | 0.013 |
| 17 | 0.849 | 2.47 ± 0.52 | 0.069 |
| 28.15 | 1.140 | 1.76 ± 0.24 | 0.147 |
| 56.93 | 1.672 | 1.29 ± 0.12 | 0.273 |
| 79.03 | 1.986 | 1.22 ± 0.11 | 0.257 |
| 109 | 2.346 | 1.15 ± 0.11 | 0.296 |
| 140 | 2.667 | 1.18 ± 0.13 | 0.391 |

Modelo declarado `τ = A·ε^(−b)`, ε ∝ v²: **b = +0.275 ± 0.037**, A = 1.84,
χ²/gl = 2.4/5, rango en v ×4.47. Sin h0=140: b = 0.291 ± 0.040. Sin 109 y 140:
b = 0.302 ± 0.048. Solo las 3 antiguas: b = 0.330 ± 0.148 (reproduce el 09-11).
Cierra la objeción 15 (modelo declarado antes de los datos nuevos).

**Objeción 16 — chequeo hecho, sin salto.** ξ₀/ξ₀(h79.03) = 0.91 y 0.83 en h109 y
h140; duración de contacto/ref = 0.86 y 0.76 (baja suave con v). Por la regla
escrita, h140 se queda en el ajuste principal. Pero T_eff(h140) = 0.39 > 0.30–0.35
(fundida) y h109 está en el límite (0.296): la bola SÍ está fundida en h140 aunque la
fuente no salte. Quitarla mueve b de 0.275 a 0.291 (no decide).
`medir_fusion.py` (g(r)) NO se corrió: tiene rutas fijas a otras corridas.

**Limitaciones — por qué no se concluye todavía:**
1. Las barras vienen de bootstrap sobre puntos de UNA trayectoria determinista por v;
   no son réplicas independientes. Pueden ser optimistas.
2. Estimador de ξ aún es el de primer cruce (Tobit); 20–35 % de los puntos están
   censurados. El punto A.2 (ξ integral) es la comprobación de robustez que falta.
3. Duración de contacto (|Uc| > 1e-9, incluye colas) y T_eff (un solo instante) son
   medidas toscas; sirven para detectar saltos, no para caracterizar la fusión.
4. Exponente medido ε^(−0.28) sigue lejos de ε^−1 (turbulencia de ondas débil).

**Bug corregido durante el análisis:** `contacto()` buscaba el mínimo de Zcm solo en
la primera mitad de la serie; en corridas largas el impacto cae después y T_eff salía
0.000. Ahora usa el mínimo global (no hay 2º impacto en la ventana).

**Siguiente:** (A.1, A.3 y B.4 ya hechos, ver abajo) Bochner (A.2), benchmark de Lamb con
h10, réplicas independientes (C.7). La limitación que ninguno resuelve: una sola
trayectoria por v y brazo de palanca corto con bola sólida (v ≤ 1.67).

### A.1 ejecutado (2026-10-12): ξ integral — la regla de decisión se cumple

`scripts/analizar_batch_Cd.sh` (7 alturas, ahora guardando C(d) de los anillos fijos
en `fig_coherencia_Cd.npz`, sin pisar los `.npz` previos) + `scripts/ajustar_tau_th_7v_int.py`.
Salida: `data/outputs/activo/ajuste_tau_th_7v_int.log`. Control: el estimador viejo
recalculado desde los `.npz` nuevos reproduce los τ_th del ajuste anterior.

| estimador | b (7 alturas) | b/σ | χ²/gl | sin h140 | sin h109 y h140 |
|---|---|---|---|---|---|
| primer cruce (viejo) | +0.272 ± 0.037 | 7.3 | 2.3/5 | +0.290 ± 0.041 | +0.301 ± 0.049 |
| integral, piso = mediana(edad ≥ 4) | +0.268 ± 0.066 | 4.1 | 1.7/5 | +0.260 ± 0.075 | +0.224 ± 0.088 |
| integral, piso = 0 | +0.280 ± 0.066 | 4.2 | 1.8/5 | +0.258 ± 0.074 | +0.220 ± 0.089 |

**Regla de decisión (escrita antes de correr):** Δ/σ_comb = −0.05 (piso por datos) y
+0.11 (piso 0), ambos < 2; b_integral/σ = 4.1–4.2 ≥ 3 → **b > 0 es un resultado**,
a reportar con ambos estimadores.

**Desviación declarada:** el piso de ξ_int no puede ser a_red (escala distinta). Se
fijó como parámetro de molestia de dos formas (mediana de ξ_int con edad ≥ 4 τ, que
sale negativa, −0.08 a −0.27 σ: anticorrelación débil en la cola; y piso = 0). b no
depende de esa elección. Sin censura (ξ_int no tiene primer bin medible).

**Matices que NO se pueden omitir al reportar:**
1. El 7.5 σ del primer cruce era optimista: con el integral la incertidumbre de b casi
   se duplica. El número honesto es ~4 σ.
2. **Sin h109 y h140 el integral da b = 0.22 ± 0.09 (2.5 σ), por debajo del umbral de
   3 σ.** Esos dos puntos son los de bola en el límite o fundida (T_eff 0.30 y 0.39).
   La regla decía "todas las alturas" y la cumple, pero ≥ 3 σ depende en parte de
   puntos con la bola fundida. Pregunta abierta para Gonzalo: ¿entran en el ajuste
   principal?
3. **La escala absoluta de τ_th depende del estimador:** integral 2.1–4.7 τ, primer
   cruce 1.2–2.5 τ. Solo el exponente b es robusto. Un valor de τ_th debe reportarse
   siempre con su estimador.
4. Las barras siguen viniendo de bootstrap sobre puntos de una trayectoria
   determinista (A.3 hecho después: con bloques el integral baja a ~3 σ, ver la sección siguiente). Bochner (A.2) y g(r) (B.4) sin hacer.

### A.3 ejecutado (2026-10-12): barras por bootstrap de bloques — la regla pasa por poco

`scripts/ajustar_tau_th_7v_bloques.py`, 600 réplicas. Salida:
`data/outputs/activo/ajuste_tau_th_7v_bloques.log`. Motivo: el bootstrap de A.1
remuestrea PUNTOS como independientes, pero los fotogramas consecutivos de una
trayectoria determinista están correlacionados y los 3 anillos de una corrida
comparten onda. Aquí se remuestrean bloques móviles de L fotogramas (dump cada
0.25 τ: L=4 → 1 τ, L=8 → 2 τ, comparable a τ_th), mismo índice de fotograma para los
3 anillos; cada réplica reajusta τ_th por altura y luego b. σ_b = desviación estándar
de b sobre las réplicas (pesos fijos). L=0 es el control por puntos.

| estimador (7 alturas) | L=0 (puntos) | L=4 | L=8 |
|---|---|---|---|
| primer cruce | +0.273 ± 0.036 (7.5 σ) | +0.280 ± 0.041 (6.9 σ) | +0.276 ± 0.039 (7.1 σ) |
| integral, piso = mediana(edad ≥ 4) | +0.263 ± 0.063 (4.2 σ) | +0.295 ± 0.096 (3.1 σ) | +0.297 ± 0.100 (3.0 σ) |
| integral, piso = 0 | +0.281 ± 0.063 (4.5 σ) | +0.313 ± 0.098 (3.2 σ) | +0.299 ± 0.096 (3.1 σ) |

Sin h140 (integral, L=4/8): 2.5–2.7 σ. Sin h109 y h140 (integral): 1.7–1.9 σ.
Primer cruce sin h109 y h140: 6.1–6.3 σ.

**Lectura:**
- **b ≈ 0.26–0.31 es estable** en los tres estimadores y los tres esquemas de
  remuestreo. Lo que cambia es la significancia, no el valor.
- El primer cruce casi no se mueve con bloques (σ_b 0.036 → 0.041): sus ~7 σ son
  robustos a la correlación temporal. Pero es el estimador con 20–35 % de puntos
  censurados.
- El integral pierde ~un tercio de la significancia: σ_b 0.063 → ~0.10, b/σ = 3.0–3.2.
  **La regla de decisión (b_int/σ ≥ 3) pasa POR POCO, no con holgura.** Con σ
  analítico (pesos de τ_e por bloques) el integral da b/σ ≈ 2.0–2.4, es decir, por
  debajo del umbral. Se prefiere σ de réplicas (mide la dispersión de b directamente)
  pero el rango plausible de la incertidumbre es amplio.
- Reportar ambos estimadores, con el integral como el prudente.

**Cautelas:**
1. Con L=8, 25–35 % de las réplicas del integral no dan un τ válido (fuera de
   0.05–20 τ o sin convergencia) y se descartan (n_rep = 412–431 de 600). Eso recorta
   la cola superior y puede SUBESTIMAR σ_b: el ~3 σ es más bien una cota optimista.
2. Solo hay 3 anillos fijos por altura y una trayectoria por v: el bootstrap por
   bloques conserva su dependencia pero no crea información ni sustituye réplicas
   independientes (C.7 sigue siendo la única forma de obtenerlas).
3. Truncar la integral antes de dmax reduciría el ruido del integral, pero sería un
   estimador NUEVO elegido tras ver estos resultados: si se prueba, se declara aparte
   y se reporta como exploratorio, sin reemplazar el de A.1.

### B.4 (2026-10-12): estructura de la bola — la frontera sólido/líquido está más abajo

`scripts/medir_fusion_bola.py` (lee solo las últimas 79 líneas de cada fotograma; ~1.5 min
las 7 alturas). Salida: `data/outputs/activo/medir_fusion_bola.log`, figura
`data/outputs/activo/fig_fusion_bola.png`. S = fracción de los 336 enlaces iniciales
(r < 1.35 σ) que sobrevive; T_eff = 2 T_B/(3N−3).

| h0 | v | S medio (post-contacto) | S final | T_eff final | T_eff máx |
|---|---|---|---|---|---|
| 10 | 0.597 | 1.000 | 1.000 | 0.013 | 0.021 |
| 17 | 0.849 | 0.952 | 0.952 | 0.069 | 0.077 |
| 28.15 | 1.140 | 0.935 | 0.935 | 0.147 | 0.168 |
| 56.93 | 1.672 | 0.888 | 0.875 | 0.273 | 0.295 |
| 79.03 | 1.986 | 0.818 | 0.699 | 0.257 | 0.371 |
| 109 | 2.346 | 0.695 | 0.560 | 0.296 | 0.425 |
| 140 | 2.667 | 0.516 | 0.420 | 0.391 | 0.478 |

- **No hay discontinuidad en S:** cae suavemente desde v ≈ 0.85. No se puede señalar un
  punto de fusión con este observable. No se fijó umbral de antemano.
- g(r) final: picos FCC nítidos en h10; se ensanchan con v; el de 1.55 σ casi
  desaparece en h109; en h140 solo queda el primer pico (líquido). S(t) sigue bajando
  hasta el último fotograma en h109 y h140 (sin meseta) y empieza a hacerlo en h79.03:
  la bola no se equilibra dentro de los 20 τ.
- **Corrección a lo escrito en la objeción 16:** h79.03 NO es una referencia sólida
  limpia. Su T_eff máx (0.371) ya supera 0.30–0.35 y su S final es 0.70. La frontera
  parece estar entre v ≈ 1.67 y 1.99, no en 2.3. Por tanto el "sin 109 y 140" de A.1/A.3
  todavía incluye puntos en el borde (79.03, quizá 56.93).
- T_eff final y T_eff máx se contradicen en h79.03 (0.257 vs 0.371): no está resuelto
  qué instante es el relevante.
- **Límites de la medida:** S mezcla fusión con deformación plástica/defectos (baja ya
  con T_eff = 0.15, donde la bola es sólida) y depende del radio de corte (1.35 σ).
  Es un indicador cualitativo, no una prueba de fase.

**Subconjunto exploratorio declarado ANTES de ajustar (2026-10-12):** "bola sólida" =
h10, h17, h28.15, h56.93 (T_eff máx < 0.30 y S medio ≥ 0.88; v ≤ 1.67, rango ×2.8, 4
puntos, 2 gl). Un solo subconjunto, elegido tras ver B.4: se reporta como
EXPLORATORIO, nunca reemplaza el ajuste de las 7 alturas ni los de A.1/A.3.

**Resultado del subconjunto "sólido" (4 puntos, 2 gl; bootstrap por bloques, 600
réplicas; `data/outputs/activo/ajuste_tau_th_7v_bloques_solido.log`).** Control: las
filas "todas (7)" y "sin 109 y 140" salen idénticas a las de A.3 (misma semilla).

| estimador | L=0 | L=4 | L=8 |
|---|---|---|---|
| primer cruce | +0.305 ± 0.063 (4.9 σ) | +0.310 ± 0.065 (4.7 σ) | +0.305 ± 0.068 (4.5 σ) |
| integral, piso = mediana(edad ≥ 4) | +0.189 ± 0.106 (1.8 σ) | +0.222 ± 0.168 (1.3 σ) | +0.220 ± 0.193 (1.1 σ) |
| integral, piso = 0 | +0.205 ± 0.110 (1.9 σ) | +0.241 ± 0.190 (1.3 σ) | +0.227 ± 0.183 (1.2 σ) |

- **El valor de b se mantiene** (0.19–0.31) al quedarse solo con la bola sólida: no es
  un artefacto de los puntos fundidos.
- **La significancia no.** Primer cruce: ~4.5–4.9 σ. Integral: 1.1–1.9 σ, muy por debajo
  de la regla de 3 σ. Con 4 puntos y rango ×2.8 no hay brazo de palanca suficiente para
  que el estimador prudente lo distinga de cero.
- Lectura honesta: **con bola sólida, b > 0 solo es sostenible a ~4.5 σ con el primer
  cruce (el estimador censurado)**. La significancia ≥ 3 σ del integral con las 7
  alturas depende de los puntos con la bola degradada (79.03, 109, 140). Es un
  resultado condicionado, no robusto, y así debe reportarse.
- Esto es exploratorio (subconjunto elegido tras ver B.4): no reemplaza nada.

## Estado — 2026-09-11

**El discriminador está medido. Da la dirección de H1 pero no cruza el umbral:
τ_th ∝ v^(−0.66 ± 0.30), es decir 2.20 σ. Falta UNA velocidad.**

Las tres velocidades existen desde el 2026-08-12/13 (batch `_zfull`, 22 GB,
5 h 37 min de cómputo), y las tres están analizadas. Nada de esto estaba en la
bitácora hasta hoy.

| corrida | v_imp [σ/τ] | ξ al pasar el frente | ξ_estela | semivida (a ojo) | eco de fondo vuelve |
|---|---|---|---|---|---|
| `ondas_N79_profunda_h28.15_zfull` | **1.140** | 2.38 σ | 1.65 σ | ~2.0–2.5 τ | 11.20 τ |
| `ondas_N79_profunda_h56.93_zfull` | **1.672** | 4.14 σ | 1.53 σ | ~2.0–2.5 τ | 14.00 τ |
| `ondas_N79_profunda_h79.03_zfull` | **1.986** | 3.97 σ | 1.39 σ | ~2.0–2.5 τ | 10.50 τ |

(v_imp = max|Vcmz| antes del contacto, leída de `bounce.dat`. Rango en v: ×1.74.
Piso común 1.12 σ = primer vecino 1.10 σ en las tres. Logs:
`data/outputs/activo/coherencia_frente_estela_0953.log` y
`data/outputs/activo/eco_fondo_zfull_0712.log`.)

**Objeción 9 — CERRADA por medición el 2026-08-13.** La losa profunda (Nz=40,
57.3 σ móviles) da una ventana limpia de 10.5–14.0 τ contra un forzamiento de
3.2 τ. La condición que era imposible ya no lo es, y lo está en las tres
alturas, no en una.

**Lo que se puede decir hoy y lo que no.** ξ_0 — la coherencia con la que nace
el frente — **sí** depende de v (2.38 → 4.14 → 3.97 σ). La semivida de la caída
**no parece** depender de v. Pero está leída a ojo sobre bins de 0.5 τ, y el
efecto que H1 predice sobre este rango de v es del mismo orden que ese bin. **No
es una medición de τ_th(v); es una lectura que no puede distinguir H1 de H0.**

### Lo que se midió el 2026-09-11 (post-proceso, sin MD nueva)

`ajustar_tau_th.py` se ejecutó por primera vez y sus tres defectos se corrigieron
en `ajustar_tau_th_robusto.py` + `ajustar_tau_th_censurado.py`:

| h0 | v_imp | τ_th [τ] | ξ₀ [σ] | σ del ajuste |
|---|---|---|---|---|
| 28.15 | 1.140 | **1.76 ± 0.24** | 2.69 | 0.303 |
| 56.93 | 1.672 | **1.29 ± 0.12** | 5.03 | 0.722 |
| 79.03 | 1.986 | **1.22 ± 0.11** | 4.89 | 0.592 |

| forma funcional | ajuste | signif. | χ² (1 gdl) |
|---|---|---|---|
| lineal en v | τ = −0.567(±0.302)·v + 2.31 | −1.88 σ | 0.553 |
| **ley de potencias** | **τ = 1.88·v^(−0.660 ± 0.300)** | **−2.20 σ** | **0.196** |

En densidad de energía (ε ∝ v²): **τ_th ∝ ε^(−0.33 ± 0.15)**.

**Potencia del test: 73.3 %. Falsos positivos: 4.9 %.** (Con el estimador viejo
de mínimos cuadrados era 28.2 % y 10.1 % — además de ciego, descalibrado.)

---

## Estado — 2026-08-09

**La pregunta NO está contestada. Lo que se sabe hoy es POR QUÉ no se puede
contestar con las corridas existentes.**

Tres tiempos medidos que chocan (todos de `ondas_N79_libre`):

| | valor | medido en |
|---|---|---|
| duración del forzamiento (contacto bola-superficie) | **3.20 τ** | `medir_pulso_contacto.py` |
| vuelta del eco del fondo rígido | **1.80 τ** | `medir_eco_fondo.py` |
| salida del frente de la zona de contacto (~10 σ) | **~1 τ** | `medir_polarizacion_frente.py` |

**La ventana limpia (1.8 τ) es más corta que el forzamiento (3.2 τ).** No se
mide un tiempo de termalización en una ventana más corta que la inyección. Y
dentro de ella el frente no se ha separado de la fuente: frente y estela son la
misma región.

**La restricción que manda es la profundidad de la losa (4.65 σ), no el ancho de
la caja (124 σ).** La superficie se agrandó en la dirección equivocada: el eco
lateral no vuelve hasta ~13 τ; el vertical vuelve a 1.8 τ.

### Números firmes de esta corrida

- velocidad del frente **4.76 σ/τ** (no 8.28; ese es el longitudinal de volumen
  de `equiparticion_y_virial.tex`)
- ρ_a = rms(v_z)/rms(v_ρ) = **1.71 ± 0.62** en el frente
- las dos anteriores son firmas independientes de **onda de Rayleigh**
  (c_R ≈ 0.5–0.55 c_L, ρ_a ≈ 1.5 para ν ≈ 0.25–0.3)
- τ_c (FWHM del pulso) = **2.10 τ**; λ_L = c_L τ_c = **17.4 σ**
- ξ (longitud de correlación de velocidad) = **3.38 σ** = 3.1 vecinos
- R_lateral ≈ **1**, R_fondo = **1**: ambos bordes reflejan todo
- ω_Debye = **33.1 τ⁻¹**; el dump a 0.25 τ está aliaseado por 2.6×

### Corregido en el registro

- **Cuáles corridas son periódicas y cuáles no** (el 2026-08-08 esto quedó mal
  anotado como "ninguna es periódica", y no es así):
  - `ondas_N79_grande` (jul 21, 18:12): **`boundary p p f`, SÍ periódica.** Es la
    corrida donde se observó el rebote por las imágenes periódicas, que es lo
    que motivó toda esta línea. La observación original era correcta.
  - `ondas_N79_libre` (jul 21, 19:18) y `ondas_N79_esponja_v2`: `boundary s s f`,
    header del dump `ss ss ff`. Aquí el eco lateral es de **borde libre**, no
    wraparound — y refleja igual de bien (R≈1, medido).
  O sea: se pasó de periódica a libre para matar el eco, y no lo mató, porque un
  borde libre también refleja del todo. Lo que sí cambió es *cuándo* vuelve.
- `ondas_N79_esponja_v2` sigue retirada (bug de `units`, ver 2026-08-08). El bug
  **ya está corregido** en `lammps/in.bounce_cluster` y el input lleva ahora un
  bloque de verificación probado contra la versión con bug.

## Objeciones

**Objeción 8 — CERRADA el 2026-08-09, y se llevó por delante el resultado.**
Con el estimador pesado por amplitud, el decaimiento τ ≈ 0.25 τ **no existe**:
es ruido en torno a cero desde el primer frame. Comparación en el mismo dato,
⟨C⟩ en 8–15 σ:

| t − t_imp | 0.05 | 0.30 | 0.55 | 0.80 | 1.05 | 1.30 |
|---|---|---|---|---|---|---|
| dirección | +0.500 | +0.390 | +0.188 | +0.061 | +0.022 | −0.007 |
| **amplitud** | −0.004 | −0.080 | +0.102 | +0.010 | +0.059 | +0.013 |

Lo que decaía eran los átomos **quietos** del campo lejano: sus velocidades
minúsculas están débilmente alineadas por el campo elástico cuasiestático de la
bola apoyándose, y el estimador de dirección los pesa igual que a los del
frente. Exactamente el defecto que la objeción 3 le achacaba a η, reintroducido
sin querer y detectado sólo al construir el estimador alternativo.

**Lo que queda medido, con el estimador bueno:** ξ = 2.12 σ, C ≈ 0 para d > 4 σ,
sin dependencia temporal. Dentro de la ventana accesible, la energía que entra a
la superficie **no tiene estructura coherente más allá de ~2 distancias
interatómicas**. Eso suena a "todo calor", pero **no es una respuesta a la
pregunta de Gonzalo**: la ventana no es válida (forzamiento activo, eco del
fondo a 1.8 τ, frente sin separarse de la fuente). Es una medición del campo
cercano de una fuente todavía encendida.

**Objeción 10 — ABIERTA. Resolución temporal.** El dump de las corridas `_zfull`
es cada **0.25 τ** y la caída dura ~2 τ: son ~8 puntos por decaimiento, y el
colapso multi-anillo los agrupa en bins de 0.5 τ con n=6. La propia sesión del
2026-08-10 ya había pedido 0.1 τ "para el sweep" y las corridas se hicieron a
0.25. Si el ajuste devuelve τ_th sin diferencia entre las tres, hay que saber
antes si esta resolución podría resolverla: no vale concluir H0 con un
instrumento que no ve el efecto.

**Objeción 11 — ABIERTA. Contaminación lateral al final de la ventana.** En las
tres corridas r_frente se satura en **61.8 σ** (semiancho de la caja) a partir de
t−t_imp ≈ 8.75 τ, y ahí ξ_frente sube (h56.93: 4.69 → 5.20) antes de caer. Esos
frames son frente reflejado, no frente. Hay que verificar que el ajuste los
excluye o que su exclusión no mueve τ_th.

**Objeción 12 — CERRADA el 2026-09-11.** Re-ajustadas sobre ventana común. El
resultado es estable entre 4, 5, 6, 7 τ y sin límite: τ idénticos dentro del
error y pendiente entre −1.6 y −2.0 σ. La ventana no fabrica el resultado.
Redacción original abajo.

**Objeción 12 (original). Las tres no se analizaron sobre la misma ventana.**
tmax fue 10 / 13 / 10 τ para h28.15 / h56.93 / h79.03, y el eco vuelve a 11.2 /
14.0 / 10.5 τ. La corrida más rápida es la de ventana más corta. Si τ_th
resultara decrecer con v, **la ventana también decrece con v**: es la primera
forma en que el resultado que confirma H1 podría ser artefacto. La segunda es la
objeción 11. Ambas se descartan hoy, sin cómputo nuevo, re-ajustando las tres
sobre una ventana común (edad ≤ 6 τ, que es donde hay datos en las tres).

**Objeción 11 — CERRADA el 2026-09-11.** Frames con r_f saturado en 61.75 σ
excluidos del ajuste. Cambia la pendiente de +0.05 a −0.82: era contaminación
real, no paranoia.

**Objeción 10 — CERRADA el 2026-09-11 por Monte Carlo.** Sí: con el estimador
Tobit, un cambio de ×1.74 en τ_th se detectaría el 73 % de las veces. Con el
estimador viejo, sólo el 28 % — por eso el resultado plano inicial no era
evidencia de H0.

**Objeción 13 — CERRADA el 2026-09-11. La recta del frente estaba sesgada.**
`medir_coherencia_frente_estela.py` ajusta r_f = c·t + inter con TODOS los
frames, incluidos los saturados. En h56.93, 18 de 46, lo que tiraba c de 5.83 a
4.44 (−31 %) y corría todo el eje de edad. Corregida, las tres c concuerdan:
5.66 / 5.83 / 6.04 σ/τ.

**Objeción 14 — CERRADA el 2026-09-11. El estimador ξ censura y produce
outliers.** `xi_de()` devuelve el primer cruce por 1/e y el primer bin medible
está en 1.125 σ: 12–13 de ~40 puntos por altura salen clavados ahí, y eso
significa «ξ ≤ 1.125», no «ξ = 1.125». Además produce saltos espurios (8.78 σ
entre dos valores de 2.1). Resuelto con ajuste Tobit + recorte 3σ. **Trampa
registrada:** recortar outliers SIN tratar la censura da −2.54 σ, aparentemente
significativo y falso.

**Objeción 15 — ABIERTA, y es de honestidad, no de física. Forma funcional
elegida a posteriori.** Se ajustó primero una recta (−1.88 σ) y después una ley
de potencias (−2.20 σ). La ley de potencias es la que predice la teoría de
termalización en redes no lineales (T_eq ∝ ε^−(n−2); Fu 2018 PRE, Wang 2020
PRL), así que la elección es defendible — pero sólo si se declara ANTES de la
próxima corrida. Ver `docs/literatura/`.

**Objeción 16 — ABIERTA. A v = 2.30 la bola ya no es sólida.** El registro dice
que la bola se funde en v ≈ 2. La corrida que más potencia aporta está en el
régimen fundido, donde el impacto es una fuente distinta: contacto más blando y
largo, y por tanto otro espectro inyectado. No invalida la medición de la
superficie, pero es un confundidor sobre τ_th(v). Se chequea con
`scripts/medir_fusion.py` y comparando la duración de contacto y ξ₀ entre
v = 1.99 y v = 2.30: si ξ₀ salta, la fuente cambió y el punto no es comparable.

**Objeción 7 — ABIERTA. χ no tiene plateau.** Factor 4.4 entre ℓ = 1.55 y
6.20 σ. Sin una ℓ con n ≫ 1 y a la vez ℓ ≪ λ, χ no es reportable. Agravante: λ
no está medida — C(d) no resuelve ninguna onda periódica.

**Objeción 9 — ABIERTA, estructural.** La ventana limpia es más corta que el
forzamiento. No se arregla con análisis; requiere losa profunda con esponja de
fondo.

**Objeciones 1, 4, 5, 6 — CERRADAS el 2026-08-09.** Ver `sesiones/2026-08-09.md`.
**Objeción 2 — CERRADA el 2026-08-03.**
**Objeción 3 — CERRADA por obsolescencia** (η retirado).

## Declaración previa (escrita 2026-10-11 23:5x, ANTES de lanzar las corridas nuevas)

Cierra el punto A.1 del plan de abajo (objeción 15).

- **Modelo:** `τ_th = A · ε^(−b)`, con ε ∝ v² (v = max|Vcmz| leída de `bounce.dat`).
- **Test:** b ≠ 0 (H1: b > 0; H0: b = 0). Ajuste Tobit con recorte 3σ, igual que
  el 2026-09-11. No se prueba otra forma funcional después de ver los datos nuevos.
- **Puntos nuevos, fijados antes de verlos:** h₀ = 109 (v≈2.3), h₀ = 10 (v≈0.63),
  h₀ = 17 (v≈0.86), h₀ = 140 (v≈2.6). Nominales; manda la v medida en `bounce.dat`.
  Los dos de baja v NO estaban en el plan del 09-11: se agregan porque amplían el
  brazo de palanca (×1.74 → ×3.6) sin entrar al régimen fundido (objeción 16), y el
  de h₀ = 10 sirve de base cuasi-armónica para el benchmark de Lamb (C.7).
- **Regla de inclusión para puntos de alta v (objeción 16):** si ξ₀ o la duración
  de contacto saltan respecto a v = 1.986, el punto se reporta aparte y NO entra
  en el ajuste principal. El ajuste principal se reporta con y sin ese punto.
- **Estimador:** el de las corridas del 09-11 (primer cruce, Tobit). Si luego se
  pasa a ξ integral (A.2), se re-ajusta TODO con el nuevo y manda el nuevo.

## Lo siguiente — plan (reescrito 2026-10-12)

**Ya hecho** (ver "Estado — 2026-10-12"): forma funcional declarada (antes A.1);
corridas v ≈ 2.35 y 2.67 (antes B.5) más dos de baja v (0.60 y 0.85); chequeo
básico de la objeción 16 (antes B.6). Rango en v: ×1.74 → ×4.47.

**El cuello de botella ya no es la MD ni el brazo de palanca.** Es que b = 0.275 ±
0.037 depende de UN estimador (primer cruce de ξ, 20–35 % censurado) y de barras que
no vienen de réplicas independientes. Todo lo de abajo ataca eso, en orden de
costo creciente. No se lanza MD nueva hasta ver el resultado de A.

### Regla de decisión — escrita 2026-10-12, ANTES de correr A.1

Con el estimador de ξ integral (A.1), se re-ajusta `τ = A·ε^(−b)` sobre las 7 alturas,
misma ventana y mismo modelo:
- Si b_integral y b_Tobit difieren menos de 2σ combinados **y** b_integral/σ ≥ 3:
  b > 0 es un resultado, y se reporta con ambos estimadores.
- Si difieren más de 2σ: manda el estimador integral (ya fijado el 09-11) y se
  reporta la discrepancia como incertidumbre sistemática.
- Si b_integral/σ < 3: no hay conclusión; la señal era del estimador.

### A. Robustez al estimador (post-proceso, sin MD; ~1 h de lectura de dumps)

1. **[HECHO 2026-10-12, ver "A.1 ejecutado"]** **ξ integral** `ξ = ∫C_amp(d) dd` en las 7 trayectorias. Requiere que
   `medir_coherencia_frente_estela.py` guarde C(d) de los anillos fijos (hoy los
   `.npz` solo guardan ξ) y re-correr sobre las 7 (~7 min c/u medidos el 10-12).
   Re-ajustar con `ajustar_tau_th_7v.py` cambiando solo el estimador.
2. **Test de Bochner** sobre C(d): la medida espectral no debe tener partes
   negativas más allá del ruido. Si las tiene, el estimador no mide una correlación.
3. **[HECHO 2026-10-12, ver "A.3 ejecutado"]** **Barras de error honestas.** Hoy: bootstrap sobre puntos de una trayectoria
   determinista. Alternativa sin MD: bootstrap por bloques (anillo × ventana de
   edad) y comparar el σ de b con el actual. Si b/σ cae bajo 3, vale la regla de arriba.

### B. Fusión (objeción 16), post-proceso

4. **[HECHO 2026-10-12, ver "B.4"]** **g(r) de la bola en h109 y h140** (T_eff = 0.296 y 0.391). `medir_fusion.py` tiene
   rutas fijas a `Nc_runs/`; hay que parametrizarlo con `--traj` y leer los dumps
   `_zfull` (la bola se extrae por tipo 2; el primer frame es FCC). Resultado esperado:
   h140 líquida, h109 ambigua. Hasta tenerlo, b se reporta con y sin h140 (0.275 /
   0.291) y con y sin h109 y h140 (0.302).

### C. Solo si A deja b/σ ≥ 3 — lo que pide un paper

5. **Potencia del test con 7 puntos.** `ajustar_tau_th_censurado.py --potencia` tiene
   `np.full(3, ...)` fijo (línea 233) y solo ajusta recta en v: hay que generalizarlo
   a 7 alturas y al modelo en ε antes de reportar potencia.
6. **Benchmark contra Lamb** (Cagniard–de Hoop, carga puntual sobre semiespacio)
   usando h10 (v = 0.60, T_eff = 0.013), que es la más cuasi-armónica que hay. No
   requiere MD nueva; sí las constantes elásticas del cristal LJ.
7. **Réplicas independientes** (solo si A.3 las pide): el sistema es determinista
   (`velocity all set 0`), así que habría que añadir ruido térmico inicial pequeño a
   `in.bounce_cluster` con semilla. Candidatas baratas: h10 y h17 (~79 y ~91 min reales; ver "Declaración previa de réplicas").
   h79.03 cuesta 144 min. No repetir una altura sin ruido: da la misma trayectoria.
8. **Reportar potencia en el manuscrito**, no solo el p.

### Declaración previa de réplicas (C.7) — escrita 2026-10-13, ANTES de correr

**Preparado, NO lanzado.** Mecanismo: `in.bounce_cluster` acepta `T_ball`, `seed` (y
`T_surf`, solo para controles); `run_ondas_profunda.sh --t-ball T --seed S`;
cola en `scripts/run_replicas_pipeline.sh`. Con `T_ball=0` todo es idéntico a las
corridas previas.

- **Ruido solo en la bola** (gaussiano, momento lineal y angular nulos, `loop geom`):
  la superficie queda fría, así el ruido no entra en C_amp(d). v_imp no cambia
  (comprobado: mismo Vcmz). `T_ball = 0.002` (energía interna inicial 0.23 ε, ~1.6 %
  de E₀ en h₀=10; T_eff de h₀=10 sin ruido es 0.013). Con 0.02 sería 16 % de E₀: descartado.
- **Prueba de humo** (Nx=Ny=8, Nz=6, h₀=5): con T_ball=0.002 y semillas 1/2, KS final
  0.0278 / 0.0265 vs 0.0219 sin ruido → las trayectorias divergen; no son la misma.
  No prueba que la variación sea suficiente en el campo de ondas lejano: eso lo dirá la
  dispersión de τ_th entre réplicas.
- **Cola:** h₀=10 y 17 × semillas 1,2,3, intercaladas (`10:1 17:1 10:2 17:2 10:3 17:3`).
  Tiempo real estimado con la fórmula medida: **79 y 91 min** (no 39 y 44 como decía C.7:
  esa cifra no incluía margen 20 ni los 22 min de preparación) → ~8.5 h las seis;
  7.5 GB cada una (266 GB libres).
- **Análisis (declarado ahora):** mismo estimador (primer cruce y integral), misma
  ventana y filtros. Por altura, σ_rep(τ_th) = desviación estándar de τ_th entre
  {zfull sin ruido, rep1..rep3}; se compara con la σ del bootstrap por bloques. Si
  σ_rep > σ_bloques, las barras anteriores eran optimistas y se ensanchan a σ_rep. b se
  re-ajusta con τ_th promediado por altura y σ_rep/√n. No se cambia el modelo.
- **Limitación conocida:** réplicas solo a v=0.60 y 0.85 (las más baratas), así que
  la dispersión medida no se extrapola sin más a v alto, donde la bola está degradada.

### Reunión con Gonzalo

Después de A.1–A.3 y B.4, no antes. Llevar: tabla de 7 τ_th(v), b con ambos
estimadores, la regla de decisión como estaba escrita, y la pregunta abierta de si
la bola fundida entra en el ajuste principal (B.4: la frontera está entre v≈1.67
y 1.99, no en 2.3; con bola sólida el integral da 1–2 σ).

### Lo que NO hay que hacer

- **No escribir la conclusión antes de A.1.** El 7.5 σ es de un solo estimador.
- **No cambiar el modelo declarado** (`τ = A·ε^(−b)`) tras ver A.1. Si se prueba otra
  forma funcional, se declara aparte y se reporta como exploratoria.
- **No lanzar más MD hasta tener A.** Más velocidades no arreglan un estimador frágil.
- **No añadir velocidades entre 1.14 y 1.99** (aportan poco, ver Monte Carlo del 09-11).
- **No re-medir con más estadística azimutal.**

### Estado del arte — hecho el 2026-09-11

`docs/literatura/estado_del_arte.html` (33 referencias). Lo que importa
para el plan de arriba:

- τ_th **es** el tiempo de relajación de Cattaneo: el coeficiente que decide si
  la EDP macroscópica de la superficie es hiperbólica o parabólica
  (ecuación del telégrafo τ∂ₜₜT + ∂ₜT = α∇²T).
- El antecedente más cercano a ξ es Latour, Chalopin & Volz, PRB 2017
  (coherencia espacial vs temporal de fonones desde MD). **Citarlo antes de que
  lo citen.** Se diferencia en que el suyo es de equilibrio y espectral; éste es
  transitorio, local y pesado por amplitud.
- La intersección «coherencia espacial resuelta en tiempo + tras impacto + en
  3D + con test de dependencia con la amplitud» no aparece en la búsqueda. Ahí
  está el hueco.
- El exponente medido, ε^(−0.33 ± 0.15), está a 4.5 σ de la predicción de
  turbulencia de ondas débil (ε^−1, anarmonicidad cúbica). Eso no es un fracaso:
  es una afirmación física concreta, porque el impacto no cumple ninguna de las
  tres hipótesis de esa teoría (débilmente no lineal, límite termodinámico,
  excitación homogénea de modos).

## Lo que NO es la pregunta activa

- El manuscrito RBEF (`borrador_rbef_v2.tex`): cerrado salvo la ronda 3.
- `onda_vs_calor_fonones.tex`: **no tocar**. La línea 440 dice "η no medido
  todavía"; hoy sabemos que η además no sirve. Reescribir la Sec. 6 es trabajo
  para cuando haya un observable que sobreviva.
- Canales de energía, N_c, f_ball, equipartición, sweep en N: terminado.
- Material de reunión, videos, comparaciones con 2012: producto.
- Fronteras GLE/PML exactas, SED completo, TTM: ver `ideas_aparcadas.md`.
- Videos del corte transversal (`render_corte_transversal.py`, modos `ke`, `vz`,
  `chi`, commits 81c22d5 y e54c4c2 del 10-ago): **producto**, y salieron el
  mismo día que el resultado ξ frente/estela. Se retoman cuando haya
  destinatario y fecha. Ver `ideas_aparcadas.md`.
