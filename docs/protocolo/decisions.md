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
- **Pendiente menor:** corregir 8.28 en los 6 scripts, cuando se decida con qué valor
  (9.534 es el de la red; el pico de KE baja a ~6.5).
- **Estado:** registrada. Sin MD nueva (D-004).
