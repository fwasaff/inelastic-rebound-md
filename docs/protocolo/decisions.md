# Registro de decisiones científicas

Registro **solo de adiciones**. Una decisión no se edita: se reemplaza con una
entrada nueva que cite la anterior (`Reemplaza: D-xxx`). Cada entrada indica quién
la propone, qué evidencia la motiva y si la autorizó el investigador.

Formato: `D-nnn — fecha hora — título`. Estados: **propuesta** / **autorizada** /
**rechazada** / **reemplazada**.

---

## D-001 — 2026-10-15 — Base de evidencia de partida

- **Decisión:** la línea base de evidencia es la auditoría
  `docs/auditoria/2026-10-15_auditoria_integral.md` (commit auditado `907396f`,
  informe en `a5900ef`). Sus estados (CONFIRMADO / PROVISIONAL / …) son los vigentes
  hasta que una etapa los cambie con evidencia registrada aquí.
- **Propone:** Director (sesión Claude Code). **Estado:** propuesta.

## D-002 — 2026-10-15 — Pregunta de trabajo provisional

- **Decisión:** pregunta de trabajo: *tras normalizar por la escala temporal de la
  fuente, ¿queda alguna dependencia de la pérdida de coherencia con la amplitud del
  impacto que no explique la respuesta elástica lineal a una fuente de duración
  variable?* Hipótesis H0 (fuente + respuesta lineal), H1 (dependencia residual con
  la amplitud), H2 (artefacto del estimador, la ventana o la resolución).
- **No reemplaza** a `docs/bitacora/00_pregunta_activa.md`; esa sustitución la
  decide el investigador (ver D-005).
- **Estado:** propuesta.

## D-003 — 2026-10-15 11:18 -03 — Declaración previa de P1 (escrita ANTES de calcular τ_c con la fuerza)

**Transparencia sobre lo ya visto.** En la auditoría del mismo día se calcularon
duraciones a partir de **Uc** (energía de interacción, no fuerza): FWHM(Uc),
(∫Uc)²/∫Uc² y la duración por encima del 1 %, con exponentes en ε de −0.43, −0.26 y
−0.24. Esos números ya se conocen; lo que sigue no es ciego respecto de ellos. Las
duraciones basadas en la **fuerza** no se han calculado todavía.

1. **Fuerza de contacto reconstruida.** F_rec(t) = M·dV_cm,z/dt + M·g, con
   M = 79, g = 0.026, derivada por diferencias centradas sobre `bounce.dat`
   (Δt = 0.1 τ). Solo se usa si (a) en caída libre F_rec = 0 dentro del redondeo y
   (b) coincide con la fuerza directa bola–superficie calculada desde el dump
   (pares a menos de 2.5σ, F = 48/r¹³), a ±10 % del pico en los frames comunes.
2. **Ventana de contacto W.** Intervalo conexo alrededor del máximo de F_rec con
   F_rec > 1 % del máximo. Sensibilidad obligatoria: umbrales del 0.1 % y del 5 %, y
   ventana fija [t_pico − 6, t_pico + 6] τ.
3. **Duración principal τ_c:** (∫_W F dt)² / ∫_W F² dt, aplicable porque F ≥ 0 en
   un contacto puramente repulsivo (c_ps = 0). Se reportan el mínimo de F_rec dentro
   de W y la fracción de impulso negativo; si el impulso negativo supera el 2 % del
   positivo, la definición se marca como dudosa. **Secundarias:** FWHM(F), J/F_max y
   la longitud de W.
4. **τ_th:** el existente, sin cambios: primer cruce (Tobit) e integral (piso de los
   datos), tomados de los logs del proyecto. Las incertidumbres son las del bootstrap
   por puntos (L=0) y por bloques (L=8).
5. **Modelo:** ln(τ_th/τ_c) = c − b′·ln ε, con ε = v², mínimos cuadrados ponderados
   por (σ_τ/τ)². La incertidumbre de τ_c se evalúa aparte, por sensibilidad.
6. **Regla de lectura** (no de decisión física):
   - |b′|/σ < 2 → «la dependencia de τ_th con ε es compatible con la de τ_c; no se
     detecta dependencia residual con esta resolución». **No implica** linealidad.
   - b′/σ ≥ 3 → «persiste una dependencia residual».
   - En medio → no concluyente.
   - Se reporta siempre el intervalo del 95 % de b′ (qué tamaño de efecto se puede
     excluir).
7. **Subconjuntos:** las 7 alturas (principal); bola sólida = {10, 17, 28.15, 56.93}
   (fijado en la bitácora el 2026-10-12). Las alturas con bola degradada
   {79.03, 109, 140} se describen por separado, sin ajuste propio (3 puntos).
8. **Colapso:** ξ frente a edad/τ_c por altura; se cuantifica con el coeficiente de
   variación de τ_th/τ_c frente al de τ_th. Inspección visual declarada como tal.
9. **Lo que P1 no puede decidir (declarado de antemano):** con un solo diseño en v,
   τ_c y ε varían juntos, de modo que cualquier cantidad ∝ ε^(−0.26) «explicaría» b
   igual que τ_c. P1 compara exponentes y formas; no separa causa.

- **Estado:** declarada por el analista; pendiente de revisión adversarial.

## D-004 — 2026-10-15 — Ninguna MD nueva sin autorización

- Ni LAMMPS ni réplicas ni el cálculo de constantes elásticas sin una autorización
  explícita registrada aquí. **Estado:** vigente (instrucción del investigador).

## D-005 — pendiente — Decisiones que requieren al investigador

Ver la lista en `docs/protocolo/roadmap.md` §6. Se registran aquí cuando se tomen.

## D-006 — 2026-10-15 — Resultado de P1 tras la revisión adversarial

- **Registro:** `revisor-critico` revisó P1 (informe §10). Se sostienen: F_rec como
  fuerza promediada, b′ ≈ 0 (solo el primer cruce acota) y la colinealidad. Se
  debilita el escalón t* ≈ τ_c (no es específico de τ_c). Las frases señaladas se
  corrigieron en el informe.
- **Propuesta del Director:** (i) no usar b > 0 como evidencia de H1; (ii) pasar a
  P2 con el pulso sintético, la recta común del frente y otro umbral como pruebas
  declaradas; (iii) diseñar el experimento de amplitud local fija (P1 §6) antes de
  pedir MD.
- **Desviación pendiente de aprobación:** D-003 1(b) (criterio puntual de la fuerza mal
  planteado; se mantiene F_rec).
- **Estado:** propuesta.

## D-007 — 2026-10-15 16:48 −03 — Declaración previa de P2 (registro posterior)

- **Registro:** la declaración previa de P2 se escribió antes de ejecutar los tests,
  en un archivo aparte: `docs/protocolo/2026-10-15_p2_declaracion_previa.md` (16:48).
  Incluye la adenda 1 (17:10, post hoc, B6b) y la adenda 2 (18:00, aclaraciones tras la
  revisión). Se registra aquí después, con la autorización del investigador (ver D-008).
- **Estado:** registrada.

## D-008 — 2026-10-15 20:15 −03 — Resultado de P2 y decisiones del investigador

- **Informe:** `docs/auditoria/2026-10-15_p2_validacion_observables.md` (con la
  revisión adversarial, §7).
- **Resultado:** ξ₁ recupera la escala de C_amp en campos controlados, pero confunde
  escala con fracción coherente; ξ_int lo dominan el modo axisimétrico largo y las
  correlaciones con cambio de signo; un pulso sin decoherencia produce un «τ_th» que
  crece con la duración de la fuente; el campo tras el pulso está estructurado (no es
  ruido); b′ de P1 es sensible a la definición de la edad.
- **Decisiones del investigador (mensaje del 2026-10-15):**
  1. La desviación de la validación de V0 (P2 §5.1: criterio max|ΔC| < 10⁻⁴ incumplido
     en 1 de ~210 parejas anillo–frame en h10, h17 y h140; |Δξ| ≤ 0.008) se **acepta con
     observación**: la validación **no cumplió** su criterio original, y el criterio no
     se cambia.
  2. Se actualizan `evidence_matrix.md` (sección fechada, conservando la tabla
     anterior) y este registro.
  3. La docstring de `medir_coherencia_frente_estela.py` **no** se corrige todavía.
     Diff inspeccionado: los cambios sin confirmar del investigador están en las
     líneas 159, 217 y 308–309 (guardado de `C_X`); la docstring está en las 20–24. No
     se solapan, pero la corrección espera autorización.
  4. La línea ξ/τ_th se **reformula**: los resultados históricos se mantienen como
     resultados del estimador original, y **se retira la interpretación de τ_th como
     tiempo de termalización demostrado**. Siguiente prueba: el nulo de dilución (P2.1),
     con predicciones fijadas antes.
  5. El experimento de superficie lineal forzada y las parejas (N, v) se aplazan hasta
     tener un observable que discrimine los mecanismos.
- **Reemplaza en parte:** D-006 (ii) («recta común del frente y otro umbral como
  pruebas declaradas»), ya ejecutado en P2.
- **Estado:** autorizada (puntos 1, 2, 4 y 5); punto 3 pendiente.


## D-009 — 2026-10-29 01:14 -03 — Resultado de la malla de definiciones para b′ (P1, objeción 17)

- **Declaración previa:** `docs/protocolo/2026-10-29_p1_malla_declaracion_previa.md`
  (sha256 `79e034c7ea7d6526…`, escrita 2026-10-29 01:00 antes de correr la malla; el hash se anotó
  en la sesión en ese momento. Se confirma en git junto con el resultado, en el mismo
  commit: la prioridad no es verificable por terceros más allá de ese hash).
- **Código:** `scripts/auxiliar_p1_malla_b_prima.py` (200 réplicas, semilla 20261029).
  Log: `resultados/superficie/malla_b_prima.log` (original en
  `data/outputs/activo/p1_escala_fuente/`). Control: b′ = +0.039 frente a +0.040 de P2.
- **Resultado (60 de 60 celdas, 7 alturas, z = b′/σ con Birge):** b′ en [−0.053, +0.156],
  media +0.038, desviación entre celdas 0.051 (σ media 0.050). max z = +3.6, min z = −1.1.
  Dos celdas cruzan 3σ (primer cruce, u = 0.20, τ_spec: +3.2 y +3.6). El estimador
  integral no pasa de 1.2σ.
- **Aplicación de la regla escrita antes:** existe una celda con |z| ≥ 3 → **«b′ no
  determinado»**. Se retiran las frases «b′ ≈ 0 en todas las variantes» y «se excluye un
  residuo mayor que ε^(−0.11)» de P1.
- **Lo que se mantiene:** en ninguna celda b′ se acerca a b ≈ 0.27 (máximo 0.156). La
  duración de la fuente explica una parte grande de b; b > 0 no es evidencia de
  anarmonicidad. Un residuo positivo de hasta ~0.15 **no se puede descartar** con este
  diseño.
- **Cautelas:** las celdas comparten τ_th y no son independientes; todas las que superan
  2σ son del primer cruce (20–35 % de puntos censurados) y la deriva crece con u. La
  malla no cubre otra elección de ξ ni otro detector de edad. Sin réplicas (C.7).
- **Revisión adversarial que la motivó:** objeciones 17–23 (ver bitácora). La 17 queda
  resuelta con este resultado; la 18 y 19 se registran; la 22 sigue pendiente de
  aprobación del investigador.
- **Estado:** registrada. Sin MD nueva (D-004).


## D-010 — 2026-10-29 01:18 -03 — Resultado de P3: constantes elásticas y velocidades de onda

- **Declaración previa:** `docs/protocolo/2026-10-29_p3_constantes_elasticas_declaracion_previa.md`
  (sha256 `571b523dfdd9063a…`, escrita 01:16 antes de calcular). Cálculo estático, sin MD.
- **Código:** `scripts/auxiliar_p3_constantes_elasticas.py`; salida en
  `resultados/superficie/p3_constantes_elasticas.log`. El solver de Rayleigh se validó
  contra el caso isótropo exacto (c_R/c_T = 0.9194 para ν = 1/4; 0.8740 para ν = 0).
- **Comprobaciones internas:** P(a₀) = +0.0005 ε/σ³, o sea a₀ = 1.5496 es el parámetro de
  red de presión nula del potencial truncado; C12 = C44 (relación de Cauchy, esperada
  para un potencial de pares).
- **Resultado (a₀ = 1.5496, ρ = 1.075):** C11 = 97.72, C12 = C44 = 55.63. A lo largo de
  [100]: **c_L = 9.534, c_T = 7.194**. Superficie (001), propagación [100]:
  **c_R = 5.258 σ/τ** (c_R/c_T = 0.731). Anisotropía 2C44/(C11−C12) = 2.64.
- **c_L = 8.28 σ/τ: NO VERIFICADO** (−13 % respecto de 9.534). Origen no localizado; no
  coincide con √(B/ρ) = 8.05 ni con las medias de Voigt. Se usa en 6 scripts y fija la
  «ventana limpia» del eco de fondo.
- **Comparación con las velocidades medidas (regla escrita antes):**
  4.76 (losa de 4.65σ) → compatible con Rayleigh (0.905 c_R); 5.66 y 5.70 → compatible
  (1.08 c_R); 5.83, 6.04 y 6.20 → más rápida que Rayleigh, por debajo de c_T (1.11–1.18 c_R).
  El frente crece con v y se separa de c_R. **No demuestra Rayleigh**: es un frente de
  energía por umbral comparado con una velocidad de fase lineal; un frente por umbral
  puede adelantarse a la fase si el pulso cambia de forma o de amplitud al propagarse.
- **Consecuencia práctica pendiente de revisar:** con c_L = 9.534 la ida y vuelta del eco
  vertical en la losa profunda (57.3σ) es 12.0 τ, no 13.85 τ (= 2·57.3/8.28). Los
  caminos oblicuos hacia los anillos de 25–50σ llegan a ~12.3–13.1 τ. Falta comprobar
  cuántos puntos de los ajustes de τ_th quedan después de esos tiempos.
- **Estado:** registrada. No cambia la conclusión de P1; sí afecta a la ventana del eco.


## D-011 — 2026-10-29 01:29 -03 — Comprobación del eco vertical y su efecto sobre b

- **Declaración previa:** `docs/protocolo/2026-10-29_eco_vertical_declaracion_previa.md`
  (sha256 `272651fa150f4c20…`, 01:21 antes de calcular). Código:
  `scripts/auxiliar_p1_eco_vertical.py`; log: `resultados/superficie/eco_vertical.log`.
- **Parte A (velocidad vertical del pico de KE, 7 corridas):** 5.37–7.18 σ/τ, mediana
  6.52. Según la regla escrita antes, «ni una ni otra» (ni 9.534 ni 8.28) en las 7. El
  pico de energía no baja a la velocidad longitudinal lineal; no se identificó por qué
  (¿cizalla dominante?, ¿pulso no lineal o dispersado?). h17 (5.37) se separa del resto.
- **Parte B (cortes por eco):** el veredicto formal es «el eco no mueve b» (|Δb| ≤ 0.36
  σ_b en B, C y D, ambos estimadores). **Pero es un resultado vacío:** en los cuatro cortes
  se excluyeron **0 puntos**. Todos los puntos de ajuste tienen t − t_imp ≤ 9.05 τ,
  porque el filtro de saturación lateral (objeción 11) descarta los frames posteriores a
  ~8.75–9.3 τ. El eco vertical más temprano llega a 12.2 τ (c_L = 9.534): margen de ≥ 3 τ.
  Los Δb pequeños del integral (−0.02) son ruido del bootstrap (los τ_th son idénticos;
  cambian las σ por la semilla), que es el piso de ruido del procedimiento.
- **Conclusión:** la ventana efectiva de los ajustes la fija la saturación lateral, no el
  eco del fondo. Esto concuerda con la auditoría (fila 10: «la ventana práctica ~8.75 τ,
  lateral, probablemente vale»). La ventana «limpia» de 13.85 τ sigue sobrestimada
  (con 9.534 serían 12.0 τ), pero no condiciona ningún resultado actual.
- **8.28 corregido en el código (2026-10-29):** `medir_pulso_contacto`, `medir_anisotropia_eta`,
  `medir_coherencia_radial`, `medir_polarizacion_frente` (curva de la figura) y `medir_eco_fondo`
  usan ahora 9.534 (c_L[100] de la red; el pico de KE baja a ~6.5, causa sin identificar).
  Los resultados ya generados con 8.28 no se recalcularon ni se reescriben; al re-ejecutar
  esos scripts las ventanas y curvas cambian (p. ej. ida y vuelta de la placa 1.12 → 0.98 τ).
- **Estado:** registrada. Sin MD nueva (D-004).


## D-012 — 2026-11-15 — Verificación numérica, Parte A (caída libre y deriva de energía)

- **Declaración previa:** `docs/protocolo/2026-11-15_verificacion_numerica_declaracion_previa.md`
  (sha256 `814057e98ab7f52e…`, escrita 16:45 antes de calcular). Código:
  `scripts/verificar_energia_caida.py`; log: `resultados/superficie/verificacion_energia_caida.log`.
- **A2 (deriva de E_tot):** pasa en las 13 corridas: max|E(t) − E(0)|/E0 entre 1.6e-4 y 9.8e-4
  (< 1e-3 E0 en todas; la mayor, `ondas_N79_grande`, 9.8e-4, está pegada al umbral). Deriva
  neta entre −1.6e-4 y +1.7e-4 E0. Ninguna corrida con esponja resultó activa (el log no
  contiene «ESPONJA 5 anillos»), así que todas cuentan para el criterio.
- **A1 (caída libre), tal como se declaró:** pasa en 10 de 13; **falla en 3** (`ondas_N79_grande`,
  `ondas_N79_libre`, `viz_N79_h28`) con |ΔZ| de 4e-2 a 1.0 σ. **Diagnóstico posterior** (no estaba en la
  declaración; se anota como tal): es la columna `time` desfasada 7, 179 y 11 pasos por el
  contador de `minimize` (ya documentado en `in.bounce_cluster`). Reajustando ese t₀ el residuo
  es 1e-15 en V y ≤1e-13 en Z (precisión de máquina). Es un fallo del eje de tiempo de la
  salida, no del integrador. Consecuencia: en esas 3 corridas `time` no es tiempo físico
  desde el arranque; todo análisis con t − t_imp sigue valiendo.
- **Parte B: ver «Parte B» más abajo** (B1 y B2 ejecutadas el 2026-11-16; B3 no).

### D-012, Parte B — 2026-11-16 — Convergencia en dt y tamaño de superficie

- **Autorización (D-004):** el investigador autorizó el 2026-11-16 lanzar B1, B2 y B3. Se
  lanzaron B1 y B2; **B3 no** (ver abajo). Criterios: los de la declaración previa
  (`2026-11-15_verificacion_numerica_declaracion_previa.md`), sin modificar tras ver datos.
- **Código y datos:** lanzador `scripts/run_verificacion_B.sh` (22 corridas, todas completas,
  0 fallos, 51–756 s cada una); análisis `scripts/verificar_convergencia_B.py`; log
  `resultados/superficie/verificacion_B.log`; datos `data/outputs/activo/verificacion_B/`.
  N = 79, c_ps = 0, bc_xy = p, h0 ∈ {18.64 (v_imp ≈ 1.0), 79.53 (v_imp ≈ 2.03)}.
- **B1a (deterministas, T_ball = 0), |Q(0.005) − Q(0.0025)|, tolerancia 0.01: FALLA en ambas.**
  h0 = 18.64: máx 0.025 (α_CM 0.025, α_TB 0.025, e₁ 0.017, α_surf 0.004). h0 = 79.53: máx 0.029
  (α_TB 0.029; α_CM 0.009, e₁ 0.008, α_surf 0.002). El orden observado sale negativo o ≈ 0 en
  casi todo (−0.7 a h0 = 18.64): no hay convergencia monótona en dt; α_surf es el único
  observable estable.
- **B1b (réplicas, T_ball = 0.01, semillas 1–4, h0 = 79.53, dif. pareada dt = 0.005 − 0.0025):
  FALLA.** Medias: e₁ −0.013, α_CM −0.013, α_TB −0.001, α_surf +0.002 (sem 0.020, 0.020, 0.026,
  0.005). La dispersión entre semillas a dt = 0.0025 (sd 0.028–0.029 en e₁, α_CM, α_TB) es
  mayor que la tolerancia. No cumple ni siquiera como «convergencia solo estadística»: con
  4 réplicas la media pareada de e₁ y α_CM excede 0.01 y su error estándar es mayor que la
  diferencia, así que el test no discrimina.
- **B2 (α_surf, dt = 0.005), tolerancia 0.01 entre las dos superficies mayores:**

  | h0 | (8,8,6) | (12,12,8) | (16,16,10) | |12 − 16| | |
  |---|---|---|---|---|---|
  | 18.64 | 0.073 | 0.106 | 0.116 | 0.0096 | PASA (por poco) |
  | 79.53 | 0.152 | 0.188 | 0.215 | 0.027 | FALLA |

  α_surf crece con el tamaño y a v ≈ 2 no ha convergido. La superficie de las corridas de
  partición (8,8,6) da α_surf entre 30 y 50 % por debajo de la (16,16,10).
- **Consecuencia (a verificar, no ya aplicada):** los α_surf, α_ball y f_ball de CLAUDE.md y de
  los borradores se midieron con (8,8,6); B2 indica que α_surf está subestimado y α_ball
  sobreestimado en esa superficie. **No se ha recalculado ni corregido ningún valor
  publicado.** α_CM y α_TB cambian menos con el tamaño pero tampoco son estables a 0.01
  (máx 0.044 entre (8,8,6) y (16,16,10)).
- **Cautelas:** (i) solo tres tamaños: no se sabe si α_surf converge con uno mayor;
  (ii) los α se leen en el primer máximo de Zcm y `bounce.dat` se muestrea cada 20 pasos
  (0.2/0.1/0.05 τ según dt); no se separó cuánto del desacuerdo en dt viene de ese
  muestreo y cuánto de dinámica caótica de la bola; (iii) 4 réplicas dan poca potencia.
- **B3 no se ejecutó.** Como está declarada (N = 1 móvil vs integración 1D con superficie
  rígida) no puede cumplirse a 1e-3 por razones físicas: la superficie móvil absorbe
  energía. Requiere cambiar el criterio (superficie congelada, átomo sobre un sitio de red);
  eso es una modificación de la declaración previa y queda pendiente de decisión del
  investigador.
- **Estado:** registrada. Parte B: B1 FALLA, B2 FALLA a v ≈ 2 / PASA por poco a v ≈ 1, B3
  pendiente. Pendientes: decidir B3; decidir si se añade una superficie mayor (p. ej.
  24×24×14) para ver si α_surf converge; no usar valores de α_surf de (8,8,6) como definitivos
  hasta entonces.

### D-012, Parte B (continuación) — 2026-11-16 — Recálculo de la partición con superficie mayor

- **Autorización (D-004):** el investigador autorizó lanzar el recálculo (8 corridas). Motivo:
  B2 mostró que α_surf crece con la superficie (8,8,6) → (16,16,10).
- **Código y datos:** `scripts/run_recalculo_superficie.sh` (exige `--go`; sin él solo lista),
  `scripts/analizar_recalculo_superficie.py`; log `resultados/superficie/recalculo_superficie.log`;
  datos `data/outputs/activo/recalculo_superficie/`. N = 79, c_ps = 0, dt = 0.005, T_ball = 0.
  (16,16,10) × 6 alturas del sweep; (24,24,14) × 2 alturas (18.64 y 79.53). 8/8 completas.
  Referencia (8,8,6): sweep antiguo `data/outputs/terminado/cluster_N79/`.
- **α_surf vs tamaño** (8,8,6) → (16,16,10) → (24,24,14):
  h0 = 18.64: 0.077 → 0.116 → 0.127 (16→24: +0.011, criterio < 0.01: **límite, falla por 0.001**);
  h0 = 79.53: 0.156 → 0.215 → 0.217 (16→24: +0.003, **cumple**).
  Para v > 0.9, α_surf sube +0.038…+0.059 de (8,8,6) a (16,16,10) en las 5 alturas.
  Con (16,16,10) α_surf va de 0.079 (v = 0.67) a 0.215 (v = 2.0).
- **N_c^ef** (de f_ball = (3N−3)/(3N−3+3N_c^ef)), media sobre las 5 alturas con v > 0.9:
  (8,8,6) = 14.7; (16,16,10) = 26.2 (publicado: 25 ± 8). Por altura con (16,16,10):
  26.3, 19.1, 24.5, 25.5, 35.7 (h0 = 18.64…79.53): **no es constante**, crece con v desde
  h0 = 28.15 (19.1) a 79.53 (35.7). Con (24,24,14): 28.1 y 35.9.
- **Qué NO se concluye:** (i) la convergencia en tamaño solo se comprobó en 2 alturas con
  (24,24,14); en las otras 4 se supone por analogía; (ii) cada valor es de una sola corrida
  determinista y B1 mostró variaciones de hasta 0.03 en α_TB y 0.025 en α_CM solo por dt:
  los cambios en α_CM y α_TB están dentro de ese ruido, los de α_surf (0.04–0.06) no;
  (iii) α_TB a h0 = 18.64 va 0.213 → 0.125 → 0.192 (no monótono, mayor que cualquier
  tendencia con el tamaño); (iv) a v = 0.67 α_ball ≈ 0.06 y N_c^ef (96) no es fiable.
- **No se ha modificado** CLAUDE.md, el borrador RBEF ni ninguna cifra publicada. Los α_surf
  y α_ball de CLAUDE.md (tablas N = 79 y reproducción) provienen de (8,8,6) y están
  subestimado/sobreestimado respectivamente (~0.04–0.06 en α_surf).
- **Estado:** registrada. Pendientes: decidir si se reescriben los α_surf/α_ball de CLAUDE.md
  y del manuscrito con (16,16,10); decidir si «N_c^ef constante» se mantiene dado que varía
  19–36 con v; B3 sigue sin decidir.

## D-013 — 2026-12-14 — Base lineal de Hunter para α_surf y criterio de Wu (post-proceso)

- **Declaración previa:** `docs/protocolo/2026-12-14_hunter_lineal_declaracion_previa.md`
  (sha256 `78571a109a8804d1…`, escrita 11:16 antes del código). Autorizada por el investigador
  («hazlo»). Sin MD nueva. Origen: revisión bibliográfica del mismo día
  (`docs/literatura/lecturas_frontera_sonido_calor.md`: Hunter 1957, Wu et al. 2005).
- **Código y salida:** `scripts/hunter_lineal.py`; log `resultados/superficie/hunter_lineal.log`
  (al final, una sección **exploratoria posterior, no declarada**); fuerzas en
  `data/outputs/activo/hunter_lineal_fuerzas.npz`. 20 corridas: (8,8,6), (16,16,10) y
  (24,24,14) × 6 alturas; (12,12,8) × 2.
- **Controles:** C1 (código vs ec. 41 de Hunter) **pasa** (1e-5). C3 (fuerza nula en caída libre)
  **pasa**. **C2 (Parseval vs FFT) FALLA: hasta 54 %.** Diagnóstico posterior (no declarado):
  no es un error de código. La FFT con la transferencia sin(ωΔt)/Δt de `np.gradient` reproduce
  Parseval a 1e-12. **La fuerza F(t) tiene contenido apreciable a ω altas que el muestreo de
  `bounce.dat` (0.1 τ, Nyquist 31 τ⁻¹) no resuelve**: a v ≈ 2 el 11 % de ∫ω²|F|² está por
  encima de 20 τ⁻¹, y en todas las corridas con v > 0.9 entre el 42 % y el 68 % está a
  ω > c_L/a (fuera de la validez de Hunter).
- **P1 (forma de R(v) = α_surf/(W_H/E₀)):** según la regla, «LINEAL» en la principal
  (24,24,14: s = −0.18 ± 0.09, pasa por 0.001 en ambas cláusulas); «DÉFICIT» con bola sólida
  en (24,24,14) (s = −0.30 ± 0.07); «LINEAL» en (16,16,10). **Como C2 falla, P1 queda NO
  INTERPRETABLE.** El exploratorio lo confirma: con la banda válida (ω ≤ c_L/a) s = +0.15 ± 0.20,
  y con el espectro completo s = −0.56 ± 0.15. El signo depende de la banda no resuelta.
- **Nivel (contexto, sin regla):** R ≈ 1 en (16,16,10) y (24,24,14) con Voigt (0.75–0.82 con
  Reuss). Hunter da el orden de magnitud correcto de α_surf (0.08–0.22) sin parámetros
  ajustables, a partir de la fuerza medida.
- **P2 (Wu explica D-012 B2):** PARCIAL. D(8,8,6) > 0 en 6/6 (déficit de 28–47 % frente a
  (24,24,14)), pero Spearman(N_e, D) = +0.09. Con T_c definido por Uc > 0 (5–8 τ: incluye las
  colas de baja fuerza), N_e > 1 en **todas** las losas, incluida la (24,24,14), así que el
  criterio no discrimina. En el exploratorio, con T_c = FWHM de F (1.5–3.1 τ): N_e(8,8,6) =
  1.15–2.31 (> 1 en 6/6), N_e(16,16,10) = 0.58–1.19, N_e(24,24,14) = 0.38–0.79 (< 1 en 6/6).
  Esto es cualitativamente lo que pide Wu, pero no estaba declarado.
- **P3 (ciega, 4 alturas de (24,24,14) nunca vistas):** cláusula 1 (Δ = α₂₄ − α₁₆ > 0 en las 4)
  **se cumple**: +0.024, +0.009, +0.008, +0.006. Cláusula 2 (Δ no crece con v, Spearman ≤ −0.5)
  **se cumple**: ρ = −1.00 sobre las 6. Cláusula 3 **se cumple de forma vacía**: con la T_c
  declarada ninguna corrida tiene N_e(16) < 1.
- **Subproducto para la línea A:** con (24,24,14), α_surf a h0 = 11.03 (v = 0.67) es 0.103,
  frente a 0.079 en (16,16,10) (+0.024, mayor que el criterio de 0.01). **La convergencia en
  tamaño a v baja no está alcanzada**; a v ≥ 1.16, 16→24 cambia ≤ 0.009.
- **Qué hace falta para decidir P1:** la fuerza de contacto con muestreo fino (≤ 0.01 τ)
  durante el contacto, es decir, **MD nueva** (repetir las corridas imprimiendo cada 1–2 pasos
  en una ventana de ~10 τ alrededor del impacto), y decidir de antemano qué banda de
  frecuencia es física (límite de Hunter ωa/c_L < 1 frente al espectro completo). Requiere
  autorización (D-004).
- **Estado:** registrada. No cambia CLAUDE.md ni el manuscrito.

## D-014 — 2026-12-14 — Hunter con la fuerza de contacto muestreada en cada paso (MD nueva)

- **Declaración previa:** `docs/protocolo/2026-12-14_fuerza_fina_declaracion_previa.md`
  (sha256 `b347c403d4961c00…`, escrita ~11:23 antes de lanzar; hash comprobado igual al
  analizar). Autorización de MD (D-004): «sí, haz el commit y lanza las corridas».
- **Corridas:** `scripts/run_fuerza_fina.sh` (opción `ffine_*` de `in.bounce_cluster`), losa
  (24,24,14) × 6 alturas, fuerza directa cuerpo–superficie (`c_Uc[3]`) cada paso (0.005 τ) en
  una ventana alrededor del primer contacto. 6/6 completas (2547–2740 s, en paralelo).
  Datos: `data/outputs/activo/fuerza_fina/`. Análisis: `scripts/analizar_fuerza_fina.py`;
  log `resultados/superficie/fuerza_fina.log`.
- **Controles:** C4 (muestreo 1 vs 2 pasos) **pasa** (1.5e-5). C5 (α_surf vs S24 original)
  **pasa** (máx 0.0007). C2' (FFT vs Parseval) **pasa** (8e-3).
- **P1' (resultado, según la regla declarada):** R_full: s = −2.44 ± 0.21 («DÉFICIT QUE CRECE
  CON v»); R_low (ω ≤ c_L/a): s = +0.15 ± 0.19 («LINEAL»). **Difieren → «DEPENDE DE LA BANDA
  DE FRECUENCIAS»; no se elige uno.** Secundario con bola sólida (v ≤ 1.72): igual (R_full
  déficit, R_low no determinado → depende de la banda).
- **Números:** R_full = 1.17, 0.84, 0.43, 0.19, 0.14, 0.10 (W_full/E₀ llega a 2.23 en v = 2:
  la fórmula de contacto puntual con el espectro completo predice más energía que E₀).
  R_low = 1.25, 1.91, 2.00, 1.84, 1.58, 1.68. Fracción de ∫ω²|F|² sobre c_L/a: 0.07 (v = 0.67)
  a 0.94 (v = 2.0). F_max fino 39.5–207.6 (el muestreo de 0.1 τ lo subestimaba hasta 16 %).
- **Consecuencia para D-013 y el borrador v4:** el «R ≈ 1 con Voigt» de D-013 se obtuvo con la
  fuerza muestreada cada 0.1 τ, que filtraba la parte de alta frecuencia. **Con la fuerza fina
  ese acuerdo desaparece**: no es un resultado sino un efecto del muestreo. Lo que se sostiene:
  α_surf es 1.3–2.0 veces la predicción de Hunter restringida a su banda de validez, sin
  tendencia resoluble con v.
- **Exploratorio posterior (no declarado), al final del log:** (i) cortando en la frecuencia
  máxima aproximada de la red (ω ≈ 27 τ⁻¹) R sigue cayendo, 1.17 → 0.28 (p = −1.42 ± 0.23): el
  exceso de la predicción no está solo sobre la banda fonónica. (ii) Con la fuerza fina,
  FWHM ∝ v^(−1.43 ± 0.23) y F_max ∝ v^(+1.59 ± 0.13); a v ≥ 1.7 el FWHM (0.7 τ) mide un pico
  aislado de una fuerza con espigas, no la duración del contacto. El exponente −0.63 de
  `tabla_articulo_S24.py` (muestreo 0.1 τ) tampoco es fiable. Lectura posible, no probada: el
  contacto no es puntual (a ≈ 2σ, ωa/c_L > 1), y el área de contacto promedia y suprime la
  radiación de las componentes rápidas de la fuerza.
- **Estado:** registrada. Corrige la lectura de D-013 sobre el nivel de R. Se ajusta el
  borrador v4 (resumen, §III.B, §III.C, discusión y conclusiones). No cambia CLAUDE.md.

## D-015 — 2026-12-14 — Sweep N y dumps de la bola con la losa 24×24×14 (MD nueva)

- **Declaración previa:** `docs/protocolo/2026-12-14_sweepN_S24_declaracion_previa.md`
  (sha256 `f2278c0b4625fbe5…`; corregida antes de lanzar, sin datos: `z_dump_bot` 1000 → 25;
  hash comprobado igual al analizar). Autorización de MD (D-004): «sí, haz el commit y lanza el
  sweep N y los dumps».
- **Corridas:** `scripts/run_sweepN_S24.sh`, 24/24 completas (2412–2935 s, 6 en paralelo, 14:05
  a 17:01). Datos: `data/outputs/activo/sweepN_S24/`. Análisis: `scripts/analizar_sweepN_S24.py`;
  log `resultados/superficie/sweepN_S24.log`.
- **Controles:** C6 (cierre) **pasa**, máx |1 − Σα| = 4.2e-4. C7 **pasa** con diferencia
  exactamente cero: `D79_h*` reproduce `S24_h*` bit a bit (el dump no altera la dinámica).
- **P4 (según la regla declarada):** N_c^ef (régimen II) = 443 ± 297 (N=13), 35.5 ± 8.6 (55),
  24.9 ± 1.7 (79), 23.1 ± 3.6 (87). Principal: β = −1.42 ± 0.32 → «DECRECE CON N». Secundario
  (sin N=13): β = −0.95 ± 0.62 → «NO DETERMINADO». **Difieren → se informan los dos, no se
  elige.** La constancia de N_c^ef en N NO se confirma con la losa de referencia. N=13 casi no
  se calienta (α_TB ≤ 0.06, f_ball ≤ 0.28): su N_c^ef no mide una capacidad del sustrato sino
  que el cúmulo es casi rígido.
- **P5:** α_TB en meseta (rango < 0.06) para N=79 (0.039) y N=87 (0.054); sin meseta para N=13
  (0.001 → 0.063, creciendo) y N=55 (0.09 → 0.28 → 0.21, rango 0.186).
- **Contexto (sin regla), 8×8×6 → 24×24×14, régimen II:** α_surf 0.080 → 0.140 (N=79),
  0.073 → 0.132 (N=87); α_TB casi igual. Para N=13 y 55, α_surf apenas cambia (0.288/0.289,
  0.212/0.237).
- **Parte B (criterio de B.4: T_eff máx < 0.30 y S medio ≥ 0.88):** sólida en v = 0.67–1.43;
  **NO sólida en v = 1.71 y 2.01** (T_eff máx = 0.325 y 0.419). En ambas falla solo T_eff: la
  estructura se conserva, S medio = 0.995 y 0.960 (S mínimo durante el contacto 0.76 y 0.74).
  T_eff máx antes del segundo contacto (0.309 y 0.405) da el mismo veredicto. **Régimen III =
  v ≳ 1.7.** La afirmación anterior de [B4] (≈30 % de enlaces rotos a v ≈ 2, pérdida gradual
  desde v ≈ 0.85) no se reproduce con esta losa y esta ventana: tras el contacto la red de
  enlaces se recupera casi entera.
- **Estado:** registrada. Se ajustan el borrador v4 (§III.A régimen III, §III.E, discusión,
  conclusiones) y CLAUDE.md.

## D-016 — 2026-12-14 — Conjunto de orientaciones de la bola, losa 24×24×14 (MD nueva, terminada 2026-12-15)

- **Declaración previa:** `docs/protocolo/2026-12-14_orientaciones_S24_declaracion_previa.md`
  (sha256 `d359faad294a4136…`, escrita ~17:22 antes de lanzar). La línea «Autorización:
  pendiente» de la declaración queda resuelta aquí: Felipe autorizó a las ~17:25 («sí, lanza las
  orientaciones y haz el commit»).
- **Corridas:** 20 orientaciones (`lammps/clusters/orientaciones_D016.txt`) × 6 alturas, N = 79,
  `scripts/run_orientaciones_S24.sh --go --jobs 6`, lanzado 17:25. Fin estimado ~08:30–09:30.
- **Estado:** 120/120 terminadas 2026-12-15 07:54. Hash de la declaración verificado sin cambios
  antes de analizar. Análisis: `scripts/analizar_orientaciones_S24.py` →
  `resultados/superficie/orientaciones_S24.log`.
- **C8/C9:** PASAN; ninguna exclusión, máx |cierre| = 3.2×10⁻⁴ E₀; las 120 tienen primer apogeo.
  Comprobación de la rotación: Z(0), V_B(0) y v idénticos a la canónica en todas.
- **Medias ± sd (n = 20):**
  | v | e₁ | α_CM | α_TB | α_ΔVB | α_surf | f_ball |
  |---|----|------|------|-------|--------|--------|
  | 0.67 | 0.70±0.11 | 0.51±0.15 | 0.22±0.11 | 0.13±0.16 | 0.14±0.07 | 0.66±0.25 |
  | 0.92 | 0.61±0.16 | 0.40±0.19 | 0.19±0.09 | 0.23±0.20 | 0.18±0.09 | 0.64±0.27 |
  | 1.16 | 0.55±0.13 | 0.32±0.14 | 0.20±0.09 | 0.27±0.16 | 0.21±0.10 | 0.64±0.24 |
  | 1.43 | 0.48±0.11 | 0.25±0.11 | 0.21±0.09 | 0.29±0.13 | 0.25±0.11 | 0.64±0.20 |
  | 1.71 | 0.43±0.07 | 0.19±0.06 | 0.20±0.06 | 0.31±0.10 | 0.30±0.10 | 0.63±0.16 |
  | 2.01 | 0.40±0.04 | 0.16±0.04 | 0.19±0.04 | 0.31±0.09 | 0.34±0.10 | 0.59±0.13 |
- **Q1:** la sd por orientación supera a D-012 en todas las alturas y canales: α_CM 0.04–0.19,
  α_TB 0.04–0.11, α_ΔVB 0.09–0.20, α_surf 0.07–0.10 (D-012: ±0.03 y ±0.004). La incertidumbre de
  «una trayectoria» de D-012 (dt y ruido térmico) era muy optimista: la orientación domina.
- **P6:** «MESETA». Principal (4 alturas 18.64–58.6): b = +0.014 ± 0.028, ⟨α_TB⟩ = 0.199
  (0.191–0.206). Secundario (3 alturas): b = +0.032 ± 0.056, también «MESETA».
- **P7:** la orientación canónica es atípica en α_CM: |z| > 2 en 3 de 30 (α_CM en v = 0.67,
  1.71 y 2.01: z = +2.1, +2.6, +4.2); α_surf canónico bajo en todas (z −0.5 a −1.3).
- **P8:** ⟨N_c^ef⟩ ± SEM = 98 ± 49, 109 ± 50, 86 ± 33, 64 ± 17, 57 ± 10, 61 ± 7; régimen II
  (80 corridas) 79 ± 16 (sd 139), frente a 24.9 ± 1.7 de la canónica (D-015). La distribución es
  muy asimétrica (N_c^ef diverge cuando f_ball → 1). No cambia el veredicto de P4, que usa solo
  orientaciones canónicas para los cuatro N.
- **Exploratorio (no declarado):** la orientación fija la partición a todas las velocidades
  (Spearman de α_surf entre alturas 0.96–1.00); r(α_TB, α_surf) = −0.70 a −0.95 por altura. El
  número de átomos de la bola a menos de 1σ de su punto más bajo predice ⟨α_surf⟩ por
  orientación (ρ = 0.85; 0.83 con 0.6σ): cara de contacto plana → más energía a la losa y
  rebote más elástico; vértice → más calentamiento interno.
- **Consecuencias:** (1) el régimen I «casi elástico» (v ≲ 0.7) es propio de la orientación
  canónica: promediado, α_TB ≈ 0.2 ya en v = 0.67; (2) la meseta α_TB ≈ 0.20 se confirma en
  promedio; (3) f_ball medio ≈ 0.6–0.66, no 0.75; α_surf medio 0.14–0.34; (4) todo lo demás con
  N = 79 (contacto D-014, Hunter D-013/14, losas D-012/13, sweep N y estructura D-015) es de la
  orientación canónica, que deposita menos energía en la losa que la típica.

## D-017 — 2026-12-15 — Cara plana, fuerza fina en orientaciones típicas y sweep N con orientaciones (MD nueva, terminada y analizada)

- **Declaración previa:** `docs/protocolo/2026-12-15_D017_declaracion_previa.md` (sha256
  `bb6d3f417ee00c83…`, escrita antes de lanzar). Autorización: Felipe, ~10:00 («Sigamos con las
  corridas que nos faltan»).
- **Corridas (158):** A = 20 orientaciones nuevas (`orientaciones_D017.txt`) en h0 = 41.47,
  prueba P9 de la cara plana con el predictor fijado `scripts/planitud_contacto.py`;
  B = fuerza fina en O11, O20, O09 × 6 alturas (P10 contacto, P11 Hunter);
  C = N ∈ {13, 55, 87} × O01–O10 × 4 alturas (P12 N_c^ef(N)).
  `scripts/run_D017.sh --go --jobs 6` → `data/outputs/activo/D017/`. Fin estimado ~06:30 del 16-12.
- **Corridas:** 158/158 terminadas el 2026-12-16 08:37, sin fallos. Hash de la declaración
  verificado antes de analizar. Análisis: `scripts/analizar_D017.py` →
  `resultados/superficie/D017.log`. Controles: C8/C9 0 exclusiones (A, C); C5' (|Δα_surf| ≤
  0.0015), C4, C2', C10 (6/6) pasan en B; n_c recalculado = valores fijados.
- **P9 (cara plana): CONFIRMADA.** ρ(n_c(1.0σ), α_surf) = +0.834, p < 1e-4 (n = 20, piso de la
  permutación). Secundarios en el sentido esperado: n_c(0.6σ) +0.80; con α_TB −0.70; con α_CM
  +0.84; juntando las 20 de D-016 (n = 40) +0.84. La frase de la cara plana pasa de exploratoria
  a resultado.
- **P10 (contacto):** O11 s = 1.37 ± 0.09 «HERTZIANO»; O20 1.23 ± 0.01 «HERTZIANO»; O09 1.10 ±
  0.02 «NO DETERMINADO» (bajo 1.2; la regla no tiene categoría para eso). La canónica (1.59,
  «NO HERTZIANO») es la atípica: el contacto «no hertziano» de D-014 es de la orientación de
  referencia.
- **P11 (Hunter): NO SE REPITE** (0 de 3). En las tres: R_full «déficit que crece con v» (como
  D-014; en O20 s = −0.06 ± 0.02, casi plano) y R_low «exceso que crece con v» (s = +0.13 a
  +0.19), no «lineal». Combinado: «depende de la banda» en las tres, como D-014. Rango de R_low:
  O11 1.19–1.51, O20 1.19–1.42, O09 1.00–1.19 (canónica 1.25–2.0).
- **P12 (N_c^ef(N), 10 orientaciones × 4 alturas):** N_c^ef = 30 ± 3 (N=13), 85 ± 13 (55),
  62 ± 18 (79), 32 ± 4 (87): no monótono. β(4 N) = +0.18 ± 0.08 «CRECE» pero χ²/ν = 16.5 (una
  ley de potencia no describe los datos); β(sin 13) = −2.03 ± 0.41 «DECRECE»; difieren, se
  informan ambas. El N_c^ef = 443 de N = 13 (D-015) era de la canónica: con orientaciones N = 13
  da 30. Secundario: meseta de α_TB solo en N = 79 y 87 (como D-015); N = 13 y 55 crecen.
- **Estado:** terminado. Pendiente: llevar P9–P12 al borrador v4 y a CLAUDE.md.

## D-018 — 2026-12-15 — Declaración previa K1: dispersión k–ω de la superficie (línea B, post-proceso)

- **Declaración previa:** `docs/protocolo/2026-12-15_kw_superficie_declaracion_previa.md`
  (sha256 `fed0fc5eea2fea94…`), escrita antes de escribir el código y sin mirar espectros. Sin MD
  nueva: usa los dumps de `ondas_N79_profunda_*_zfull` (7 velocidades, losa 80×80×40).
- **Velocidades teóricas fijadas antes:** `scripts/velocidades_superficie_001.py` (valida
  c_R[100] = 5.258 de D-010): [110] c_L = 11.094, c_T = 7.194 (SV) y 4.424 (SH), c_R = 5.876.
- **Reglas:** R1 identificación en [100] (velocidad ±10 %, polarización elíptica, localización en
  profundidad); R2 lo mismo en [110]; R3 ¿la anisotropía explica el frente 5.66–6.18?; R4 reparto
  de potencia por rama contra v (toca a H1). Controles K1a (campo sintético), K1b (Parseval), K1c
  (corte de k).
- **Corrección a la descripción de los datos (2026-12-15, al extraer, antes de mirar espectros):**
  la declaración dice «periódica en x, y»; el log de LAMMPS dice `boundary s s f`: **bordes
  laterales libres** (81 columnas de átomos, 12 960 por capa, no 12 800). Las reglas no cambian:
  la relación de dispersión no depende del borde. Cambian dos cosas: a t ≳ 10 τ el frente se refleja
  en los bordes libres en vez de cruzarse con imágenes, y la malla Δk = 2π/L deja de ser exacta. K1b
  (Parseval) mide justo eso y pasa: 0.973.
- **Lecturas de detalles que la declaración no fijaba** (escritas en el código antes de los datos):
  ±ω plegados; R1(b) con la media de |fase| sobre los k; R1(c) con P_z en la cresta. «5 corridas de
  bola sólida (v ≤ 1.67)» son 4 con ese corte; se usa el corte en v.
- **K1a PASA** (c = 5.500 en [100] y [110]); **K1b PASA** (0.973).
- **Resultados** (`resultados/superficie/kw_superficie.log`, `fig_kw_superficie.png`):
  - **R1 [100]: RAYLEIGH (5 de 7)**; h17 y h28.15 «NO IDENTIFICADA». En esas dos K1c falla porque la
    cresta salta a otra rama en k ≥ 0.6; con k ≤ 0.6 (regla declarada) c/c_R = 0.874 y 0.889, que
    quedan fuera del ±10 % por poco. Polarización elíptica en las 7 (|fase| 86–105°). Localización
    en las 7: P_z a profundidad λ (capa 16) = 0.034–0.039 de la superficie.
  - **R2 [110]: RAYLEIGH (7 de 7)**, c = 5.69–5.71 = 0.97 c_R[110]; fase 88–94°; P(λ)/P(0) ≈ 0.02.
    Es la cresta sagital de [110] (PSAW en el lenguaje de Maznev 2003), no la SH (4.42).
  - **Objeción 8 («es Rayleigh: no demostrado»): cerrada en lo esencial.** La onda dominante en P_z
    es superficial, elíptica y lenta (≪ c_T) en las dos direcciones y en todas las v.
  - **Discrepancia abierta:** en [100] la cresta va a 4.6–4.8 σ/τ = 0.87–0.92 c_R del continuo
    (5.258), ya desde k ≈ 0.2, donde la dispersión de la red no debería pesar. Candidatos, sin
    comprobar: (i) c_R[100] sobreestimado (constantes de D-010); (ii) sesgo de la cresta por la
    duración finita del pulso a k bajo; (iii) dispersión por la profundidad finita a k < 0.3
    (Shugaev 2020, H ≥ 3λ). En [110] la diferencia es solo del 3 %.
  - **R3:** el frente (u = 0.15) queda EXPLICADO por la cresta de [110] en h10–h56.93 (−0.6 a
    +3.3 %) y NO EXPLICADO en h79.03–h140 (+6.1 a +8.5 %): con v alta el frente va más rápido que
    cualquier cresta lineal. Lectura (no declarada): coherente con la no linealidad positiva del LJ
    (Shugaev 2020: la fase compresiva va más rápido) o con que el umbral del 15 % es sensible a la
    amplitud.
  - **R4:** f_R [100] **SUBE** con v (b = +0.041 ± 0.016); f_R [110] **BAJA CON v** (b = −0.038 ±
    0.017). Con la bola sólida (v ≤ 1.67, n = 4; la declaración decía «5», pero con ese corte son 4)
    las dos dan **SIN TENDENCIA**. Signos opuestos por dirección y nada con la bola sólida: R4 no da
    apoyo limpio a H1. La fracción «otro» (fuera de las ramas lineales) es 45–59 % en [100] y
    16–24 % en [110].
- **Causa de la cresta lenta en [100] (exploratorio, 2026-12-15; `scripts/dispersion_red_superficie_001.py`,
  `scripts/explorar_cresta_kw_100.py`, logs en `resultados/superficie/`):**
  1. **Constantes elásticas correctas.** La dinámica de red armónica de la misma losa (LJ rc = 2.5,
     a₀ = 1.5496, 80 capas, 2 fijas) da en volumen 7.194 / 9.534 [100] y 4.424 / 7.194 / 11.094
     [110], idénticas a D-010.
  2. **Dispersión de la red: −3 %.** La Rayleigh de la red en [100] va de 5.24 (k = 0.15) a 5.06
     (k = 0.8); el ajuste por el origen en los k de K1 da 5.105 (continuo: 5.258). En [110] da 5.745,
     y la MD 5.69–5.71 (−1 %).
  3. **Fuga angular en k descartada.** La onda superficial es más lenta justo en [100] (5.17 a
     k = 0.4) y más rápida fuera (5.34 a 20°): la fuga subiría la cresta.
  4. **Forzamiento del contacto descartado.** Con solo t > t_imp + 8 la cresta [100] baja más
     (4.3–4.8).
  5. **Causa principal: los bordes laterales libres** (`s s f`). Con t < t_imp + 10 (antes de que el
     frente llegue a los bordes) c[100] = 4.95–5.04 en h10, h28.15, h56.93 y h140, frente a
     4.79–4.99 con todo el registro: queda a −1 a −3 % de la red. Quitar 20 σ de borde ayuda menos
     (4.82–5.14). Con la misma ventana corta [110] baja 0–3 % (5.54–5.72): la ventana de 12 τ
     sesga hacia abajo en ese orden, así que el residuo de [100] cabe en ese sesgo. La franja de
     borde sola (y < 12 σ) da crestas ruidosas e inconclusas. Lectura: las aristas paralelas a [100] (y = 0, L) y las reflexiones en los
     bordes x = 0, L contaminan el corte [100] en la segunda mitad del registro; el corte [110] no
     es paralelo a ningún borde y no se ve afectado.
  - **Consecuencia para K1:** los «NO IDENTIFICADA» de h17 y h28.15 en [100] vienen de esa
    contaminación, no de la física de la onda. El veredicto declarado se mantiene como está (5 de 7);
    para comparar velocidades la referencia correcta es la dinámica de red (5.105), no el continuo.
    En los análisis futuros con estas losas: ventana t < t_imp + 10 o una losa periódica.
- **Estado:** K1 terminado; K2 declarado (D-019).

## D-019 — 2026-12-15 — Declaración previa K2: energía por modo resuelta en el tiempo (línea B, post-proceso)

- **Declaración previa:** `docs/protocolo/2026-12-15_K2_energia_por_modo_declaracion_previa.md`
  (sha256 `9992508624a42722…`), escrita antes del código y sin proyectar ningún cuadro. Solo se
  miraron el primer y último cuadro del dump y el intervalo Uc > 0.01 ε de `bounce.dat`, para fijar
  la ventana [t_c + 1 τ, fin del dump] (≈ 15 τ). Sin MD nueva; mismas 7 corridas que K1.
- **Idea:** en un cristal armónico la energía de cada modo es constante tras apagarse la fuente
  (bordes, fondo y conversiones de modo son lineales). El reparto entre frecuencias después del
  contacto mide anarmonicidad (H1) sin el confundidor de la fuente (P1, D-009).
- **Estimador:** proyección instantánea de u y v de la losa entera sobre los modos de la losa
  (001) periódica (234 g.d.l. por k∥, 13 122 k∥ de la FFT por capa); f_hi = fracción de energía
  sobre la mediana de frecuencias de la base (0.5 en equipartición); f_S = fracción en modos
  superficiales.
- **Reglas:**
  - R1: pendiente de f_hi(t) con ±3 se (bootstrap de bloques de 2 τ); si no se mueve, cota τ_eq.
  - R2: ¿s crece con v? Globales: «APOYA H1» / «COMPATIBLE CON H0» / «NO CONCLUYENTE».
  - R3: lo mismo para f_S (mecanismo de Shugaev).
  - R4: reparto en t_c + 1 τ, descriptivo.
  - Controles: K2a (un modo sintético), K2b (armonicidad en h10, 5 %), K2c (referencia),
    K2d (conservación), más el diagnóstico de bordes.
- **Corrección a la descripción de los datos (al escribir el código, antes de proyectar):** la losa
  tiene **5 capas fijas**, no 2 (región z ≤ 2 celdas; 64 803 átomos fijos según `lammps.log`). La base
  tiene 3 × 75 = 225 g.d.l. por k∥, no 234. Las reglas no cambian. (La dinámica de red de K1 usó 2
  fijas; para las crestas superficiales de K1 no importa.)
- **K2a y corrección del estimador (antes de proyectar datos):** con E_λ = ½|Q̇|² + ½ω²|Q|², K2a
  **NO PASA** (fracción en λ₀: 0.77 superficial [100], 0.92 y 0.94 volumen; E/2⟨KE⟩ = 1.26 en el
  superficial). Causa: la FFT de periodo 162 sobre 161 columnas con bordes libres trata la columna
  vacía como átomos clavados y la «costura» infla la energía potencial. Se corrige el estimador como
  prevé la declaración: **K_λ = |Q̇_λ|²** (2 × cinética del modo; su promedio temporal es E_λ en un
  sistema armónico, Parseval exacto, sin desplazamientos ni referencia). Con él K2a **PASA**: 0.986,
  0.982, 0.988; Σ K varía ≤ 1.2 % en el periodo (`resultados/superficie/energia_modos_k2a.log`).
  K2b pasa a ser el virial: ⟨Σ K⟩ en la ventana frente a E_true. K2c queda como diagnóstico.
- **Referencia de E_true corregida en la puerta K2b (2026-12-16, antes de mirar R1–R4):** con
  Σ(ke + pe − pe₀) del dump, K2b daba −12.6 % en h10 (NO PASA) y K2d 18 %. Causa: (1) el primer
  cuadro del dump de h10 ya está en contacto (U_c = 0.37), y la losa ya tenía 0.197 ε (13 % de su
  energía final); (2) el dump guarda pe con 6 cifras, más grueso que la variación por átomo en
  h10. La declaración prevé corregir la referencia si K2b no pasa: E_true pasa a ser el balance
  de thermo (KS + PE_surf de bounce.dat, toda la losa, respecto de t = 0, antes del contacto),
  interpolado en los cuadros. Con eso, en h10: K2b −0.16 % PASA, K2c 0.0005, K2d < 0.01 %. La
  suma del dump queda como diagnóstico. Desfase de la referencia en las otras: h17 0.025 ε,
  h28.15 0.001, el resto 0.
- **Resultado K2 (2026-12-16, `resultados/superficie/energia_modos.log`, `fig_energia_modos.png`):**
  controles K2b, K2c y K2d 7/7. **Veredicto global: NO CONCLUYENTE** (R2 «BAJA CON v»; h10 da
  «HACIA ARRIBA», el suelo lineal; 0/7 «CONSERVADO»). R1: f_hi «HACIA ARRIBA» en las 7, con
  pendientes casi iguales (8.1e-4 en h10 → 5.7e-4 τ⁻¹ en h140), así que la deriva no distingue la
  corrida más armónica de las demás. R3: f_S «HACIA ABAJO» en las 7; b > 0 (cae más lento a v
  alta), al revés de lo que predice Shugaev. R4: f_hi en t_c + 1 τ crece con v (0.0001 → 0.10;
  equipartición 0.5); f_S 0.54 → 0.25 (Miller–Pursey 0.67).
  Lectura (no regla): el contenido de alta frecuencia lo fija el contacto y crece con v; en los
  ~15 τ siguientes no se redistribuye por encima del suelo lineal (T(ω) de h140 en t_c + 1 τ y al
  final casi iguales). La caída de f_S ocurre a la vez en todas las corridas (~7–9 τ tras t_c),
  cuando la Rayleigh llega a los bordes libres (la fracción en bordes sube de 0 a ~0.4): es del
  borde y de la base periódica, no de la física. Aunque toda la deriva de f_hi fuera física,
  pasar de 0.10 a 0.5 tomaría ≳ 700 τ.
- **Estado:** K2 terminado (NO CONCLUYENTE según la regla). Pendiente: llevarlo al borrador de
  superficie (E3–E4) y a la pregunta activa.

## D-020 — 2026-12-16 — F1: paquete de onda superficial de amplitud controlada (línea B, MD nueva)

- **Autorización (D-004):** Felipe, 2026-12-16: «quiero que dejes esto corriendo toda la noche»,
  sobre el plan `docs/protocolo/2026-12-16_plan_lineaB_MD_nueva.md`. Se corre la ruta corta del
  plan (F0 + F1); F2 y F3 no.
- **Declaración previa:** `docs/protocolo/2026-12-16_F1_paquete_onda_declaracion_previa.md`
  (sha256 `8291c4cddfd298ec…`), escrita antes de correr ninguna dinámica del paquete.
- **F0.1 (sin MD):** amplitud de la cresta de Rayleigh a r = 15 σ en los dumps viejos
  (`resultados/superficie/amplitud_onda_lineaB.log`): ε = A/c_R = 0.003–0.012 en [100] y
  0.003–0.027 en [110] (h10 → h140).
- **Sistema:** losa periódica de 24 × 24 × 40 celdas (92 160 átomos; 5 capas fijas), sin bola.
  El estado inicial es el modo de Rayleigh de la base de K2: [100] con |k| = 0.338 (c = 5.19) y
  [110] con |k| = 0.478 (c = 5.81). ε ∈ {0.0004, 0.004, 0.012, 0.027, 0.060}, 500 τ, más el
  control con N = 36.
- **Prueba de humo** (4 τ, T_seed = 0, ε = 0.004 en [110]; antes de la declaración del hash,
  sin mirar nada más que el cierre): f0 = 0.998, E_proj/E_true = 0.996.
- **Cambio menor antes del hash:** thermo con formato %.15g para resolver E_true con ε = 0.0004.
- **Corridas:** `scripts/run_paquete_F1.sh todo` → `data/outputs/activo/paquete_F1/`.
- **V3 PASA** (`resultados/superficie/F1_v3.log`): f0 ≥ 0.998, cierre ≤ 0.5 %. Producción lanzada
  a las 18:12; 11/11 corridas rc = 0, terminadas a las 23:27.
- **Resultados** (`resultados/superficie/F1_paquete.log`, `fig_F1_paquete.png`):
  - **R2: APOYA H1 (por la regla), pero como UMBRAL, no como ley de potencia.** Con ε = 0.004,
    0.012 y 0.027, f_inc(500 τ) queda en el nivel de la semilla (≈ 1.0e-4, igual al suelo) en
    las dos direcciones. Con ε = 0.060 sale de golpe: 0.28 en [100] (τ₁₀ = 400 τ) y 0.033 en [110].
    El crecimiento de 0.004 a 0.027 que hace pasar la regla es del orden de 1e-6 (≈ ruido).
  - **R3: IRRELEVANTE EN EL REBOTE en las dos direcciones.** τ_imp > 1.5e4 τ en [100] y
    > 6.9e3 τ en [110] (cotas con p = 2). Medido sin extrapolar: con la amplitud máxima de un
    impacto real, la onda no pierde nada detectable a calor en 500 τ (33 veces la ventana de K2).
  - **C1 NO CONVERGE:** f(500) con N = 36 / N = 24 = 0.72 a ε = 0.060. Lectura: la salida es una
    inestabilidad (crecimiento exponencial tras un retardo) y su retardo depende de la caja. No
    afecta a ε ≤ 0.027, donde no hay salida en ninguna caja medida.
  - **C2 PASA** en las 11 corridas (|ΔE/E| ≤ 2.5e-4). C3: E_proj/E_true = 0.997–1.002.
  - **R4:** a ε = 0.060 la energía va primero a armónicos coherentes (2ω₀ en [100]) y luego a la
    zona alta del espectro (ω ≈ 11, 18, 25). Con ε ≤ 0.027 hay armónicos coherentes (hasta 9 % en
    [100] con 0.027), pero ningún calor.
- **Lectura (no es regla):** a T = 0, la conversión anarmónica de la onda de Rayleigh tiene un
  umbral de amplitud entre ε = 0.027 y 0.060. Todo impacto real (ε ≤ 0.027, y menor lejos del
  contacto porque la onda se abre) queda por debajo. La imagen «frente coherente, estela que
  termaliza» no tiene mecanismo en la escala del rebote: el calor del sustrato es el que deja el
  contacto (K2). Pendientes: (i) T > 0 (F1b) puede bajar el umbral; (ii) losa sin caja periódica
  (más canales de decaimiento).
