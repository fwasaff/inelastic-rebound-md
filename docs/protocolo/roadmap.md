# Plan de investigación — etapas, dependencias y agentes

**Creado:** 2026-10-15. **Base de evidencia:** `docs/auditoria/2026-10-15_auditoria_integral.md`.
**Registro de decisiones:** `docs/protocolo/decisions.md`. **Matriz viva:** `docs/protocolo/evidence_matrix.md`.

## 0. Cómo encaja con lo que ya existe

| Función | Documento | Acción |
|---|---|---|
| Pregunta activa e hipótesis | `docs/bitacora/00_pregunta_activa.md` (sin confirmar en git) | **Se mantiene.** Propuesta de actualización a la pregunta de D-002: decisión del investigador (§6) |
| Bitácora de sesiones | `docs/bitacora/sesiones/` | Se mantiene |
| Auditorías e informes de etapa fechados | `docs/auditoria/` | Aquí van los informes de cada etapa (P1: `2026-10-15_p1_escala_fuente.md`) |
| Decisiones científicas | `docs/protocolo/decisions.md` | **Nuevo** (no existía registro de decisiones solo de adiciones) |
| Matriz de evidencia viva | `docs/protocolo/evidence_matrix.md` | **Nuevo.** La de la auditoría es una foto fechada; esta se actualiza por etapa |
| Plan por etapas y agentes | este archivo | **Nuevo** |
| Definición de agentes | `.claude/agents/*.md` (mecanismo nativo) | No se crea `docs/agents/`: los roles se definen donde Claude Code los lee. Los borradores están en §4; **instalarlos o modificarlos requiere autorización** |

## 1. Pregunta de trabajo e hipótesis (D-002, provisional)

*Tras normalizar por la escala temporal de la fuente, ¿queda alguna dependencia de
la pérdida de coherencia con la amplitud del impacto que no explique la respuesta
elástica lineal a una fuente de duración variable?*

- **H0:** la fuente más una respuesta aproximadamente lineal explican la evolución.
  Consecuencia exacta usada en P1: C_amp es invariante ante el reescalado de la
  amplitud de v, así que en un medio lineal ξ(edad) depende de la fuente solo a
  través de la **forma** normalizada F(t)/F_max, no de su magnitud.
- **H1:** queda una dependencia con la amplitud a forma de fuente fija.
- **H2:** parte o toda la dependencia aparente la producen el estimador, las
  ventanas o la resolución.
- **H3** (añadida tras P1): el «decaimiento» de ξ es el **paso del pulso** por el
  anillo (cinemático), no una pérdida de fase en el lugar. Es compatible con H0 y
  no excluye que H1 actúe en otra escala.

## 2. Etapas

| Etapa | Pregunta | Depende de | Entregable | Criterio de aceptación (fijado antes) | Estado |
|---|---|---|---|---|---|
| **P0** Congelar | ¿Qué existe, qué se reproduce y qué falta? | — | Auditoría + este plan + decisiones + matriz viva | Cada resultado tiene fuente, script y estado | **Hecho** (auditoría 2026-10-15) salvo confirmar en git los 10 archivos sin seguimiento (§6) |
| **P1** Escala de la fuente | ¿Persiste la dependencia de τ_th con ε tras considerar la duración real del contacto? | P0 | `docs/auditoria/2026-10-15_p1_escala_fuente.md` | Ver D-003: τ_c reconstruible y justificado; b′ con IC95; sensibilidad; colapso; regímenes separados | **Ejecutada** (análisis) y revisada por `revisor-critico`; pendiente de decisión del investigador |
| **P2** Observable ξ | ¿Qué mide ξ en campos controlados? | P1 documentada | Informe + script de campos sintéticos + tests | Para cada campo sintético (onda circular de λ conocida, onda + ruido, ruido puro, pulso de duración conocida que atraviesa el anillo) se sabe qué ξ y qué «τ_th» devuelve; definición defendible elegida **antes** de aplicarla a los datos | Pendiente |
| **P3** Propagación y modos | ¿Qué es el frente y cuál es la ventana válida? | P2 (para saber qué componente medir); el cálculo elástico necesita autorización | Constantes C11, C12, C44 → c_L, c_T, c_R; estimador de eco corregido; sensibilidad al umbral del frente | La etiqueta de modo se apoya en al menos dos firmas independientes (velocidad y polarización/decaimiento en profundidad) comparadas con alternativas (placa, P, S) | Pendiente |
| **P4** Termalización | ¿Hay redistribución hacia el equilibrio local? | P2, P3 | Definición operativa + medidas por componente con la media local restada | Definición escrita antes de medir; se distinguen relajación del observable, redistribución y equilibrio | Pendiente |
| **P5** Estado del arte | ¿Qué es conocido y qué podría ser nuevo? | En paralelo desde ya | Tabla de trabajos con DOI verificados | Cada afirmación de novedad cita la búsqueda (bases, términos, fecha) y lo que no se encontró | Pendiente |
| **P6** Reproducibilidad | ¿Puede un tercero regenerar tablas y figuras? | Continuo | `pyproject` válido, dependencias, tests de estimadores, scripts confirmados | `pip install -e .` funciona; los tests pasan; cada figura del informe sale de un comando documentado | Pendiente |

**Orden:** P0 → P1 → P2 → (P3 ∥ P5) → P4 → P6 final. P6 avanza con correcciones
de bajo riesgo en cualquier momento, sin tocar definiciones físicas.

## 3. Protocolo de trabajo

**Ficha de trabajo** (la emite el Director antes de cada análisis y se pega al
inicio del informe de la etapa): pregunta; hipótesis y alternativas; evidencia
disponible; datos y archivos; método y supuestos; criterios de aceptación (con fecha
y hora, y en `decisions.md`); riesgos de sesgo; entregable; revisión independiente
requerida.

**Informe de agente:** hechos verificados · resultados calculados · interpretaciones ·
incertidumbres · objeciones/alternativas · archivos y comandos para reproducir ·
recomendación (continuar / revisar / detener).

**Reglas:** lo exploratorio se marca como tal; las desviaciones de una declaración
previa se registran, no se corrigen en silencio; ninguna afirmación pasa a la matriz
viva como CONFIRMADA sin revisión del Auditor adversarial; las discrepancias entre
agentes se registran con el supuesto que las origina y la comprobación que las
resolvería.

## 4. Arquitectura de agentes

**Mecanismo verificado en este entorno:** subagentes de proyecto definidos en
`.claude/agents/<nombre>.md`, con frontmatter `name`, `description`, `tools` y
`model`. El repositorio ya tiene 5 (`arbitro-rbef`, `director-investigacion`,
`revisor-critico` [sin seguimiento], `revisor-lammps`, `verificador-numerico`). Se
invocan desde la sesión principal; cada uno arranca sin el contexto de la
conversación, de modo que su prompt debe incluir la ficha de trabajo.

**Propuesta: reutilizar 4, añadir 2 y fusionar 1.** Siete agentes separados
duplicarían el contexto y las responsabilidades.

| Rol pedido | Implementación | Cambio necesario |
|---|---|---|
| 0 Director científico | **Sesión principal** + `director-investigacion` como consulta de foco | Actualizar su texto: hoy fija «b > 0» como pregunta y no conoce `decisions.md` |
| 1 Física del sistema | `revisor-lammps` **ampliado** (ya lee inputs contra el manual y la física del proyecto) | Añadir: balances de momento y energía, derivación de fuerzas, regímenes de la bola, criterio onda/placa |
| 2 Estadística e inferencia | **Nuevo** `estadistico` | Crear (borrador abajo) |
| 3 Observables y señales | **Nuevo** `analista-observables` | Crear (borrador abajo) |
| 4 Bibliografía | Sin agente propio por ahora (`arbitro-rbef` es del manuscrito y no sirve) | P5 se ejecuta desde la sesión principal con una ficha y búsqueda verificable (Consensus/WebSearch, DOI registrados). Si P5 crece, se crea un agente `bibliografia` |
| 5 Auditor adversarial | `revisor-critico` | Redirigir: de «tumbar b > 0» a «tumbar cualquier fila que vaya a pasar a CONFIRMADO en la matriz viva». Confirmarlo en git |
| 6 Reproducibilidad | `verificador-numerico` **ampliado** (ya cruza números contra datos y scripts) | Añadir: inventario de archivos sin seguimiento, versiones, tests, comandos |

**Borradores de los agentes nuevos (para instalar con autorización):**

```markdown
---
name: estadistico
description: Revisión de inferencia en el resultado activo — ajustes de exponentes, incertidumbres (bootstrap por puntos/bloques), sensibilidad a los 7 puntos, selección post hoc, potencia. Úsalo antes de que un número entre en la matriz viva o cuando una regla de decisión "pasa por poco". No interpreta σ como prueba de mecanismo.
tools: Read, Grep, Glob, Bash
model: opus
---
Lee primero docs/protocolo/decisions.md (declaraciones previas) y la ficha de trabajo
recibida. Para cada ajuste: reproduce el número desde el script, separa error de
ajuste / variabilidad entre trayectorias (no existe: 1 trayectoria por v) /
sistemático (definiciones), haz leave-one-out y subconjuntos declarados, reporta
IC95 y qué tamaño de efecto se excluye. Señala toda elección hecha tras ver datos.
Las 7 velocidades NO son réplicas. Entrega: hechos / cálculos (comando exacto) /
interpretación / objeciones / recomendación. No edites scripts ni datos.
```

```markdown
---
name: analista-observables
description: Auditoría y validación de observables de la línea superficie (ξ, C_amp, frente, polarización, eco). Construye campos sintéticos de respuesta conocida y dice qué mide realmente cada estimador y dónde falla. Úsalo antes de adoptar o cambiar un observable.
tools: Read, Grep, Glob, Bash, Write
model: opus
---
Para cada observable: definición matemática exacta desde el código (no desde
comentarios), magnitud que pretende medir, qué mide realmente, normalización,
perillas (bins, umbrales, anillos, dmax, resta de media), sesgos geométricos y
de muestreo (dump 0.25 τ), y prueba con campos sintéticos. Solo escribe archivos
NUEVOS marcados como auxiliares; nunca modifica scripts existentes ni datos.
Distingue coherencia estadística, correlación cinemática y transporte de energía.
```

**Instrucción para el Director (sesión principal):** antes de cada etapa, emitir la
ficha y registrar en `decisions.md` los criterios con fecha; después, pasar el
informe a `revisor-critico` (y a `estadistico` si hay ajustes) y registrar en la
matriz viva solo lo que sobrevive, con el veredicto adjunto.

## 5. Archivos de esta reorganización

| Archivo | Acción | Por qué |
|---|---|---|
| `docs/protocolo/roadmap.md` | creado | Plan, etapas, protocolo, agentes |
| `docs/protocolo/decisions.md` | creado | Registro solo de adiciones; contiene la declaración previa de P1 (D-003) |
| `docs/protocolo/evidence_matrix.md` | creado | Matriz viva (la de la auditoría queda como foto) |
| `docs/auditoria/2026-10-15_p1_escala_fuente.md` | creado | Informe de P1 |
| `docs/auditoria/fig_p1_escala_fuente.png` | creado | Figura de P1 |
| `scripts/auxiliar_p1_escala_fuente.py`, `scripts/auxiliar_p1_fuerza_directa.py` | creados (auxiliares) | Cálculos de P1; no forman parte de la cadena del proyecto |
| `data/outputs/activo/p1_escala_fuente/` | creado (no versionado) | Salidas de los auxiliares |
| `.claude/agents/*.md` | **propuesto, no tocado** | Requiere autorización |
| `docs/bitacora/00_pregunta_activa.md`, `CLAUDE.md`, `pyproject.toml` | **propuesto, no tocado** | Requiere autorización; el primero tiene cambios tuyos sin confirmar |

## 6. Decisiones que requieren al investigador

1. Confirmar en git los 10 archivos sin seguimiento y los 4 modificados (de ellos
   depende la reproducibilidad del resultado vigente).
2. Adoptar o no la pregunta de D-002 y la hipótesis H3 en `00_pregunta_activa.md`.
3. Aceptar o rechazar la desviación de P1 respecto de D-003 (criterio de validación
   puntual de la fuerza, ver el informe §3.2).
4. Instalar o modificar los agentes (§4).
5. Autorizar el cálculo estático de constantes elásticas (P3; minutos de CPU).
6. Autorizar, si P2 lo justifica, el **experimento que rompe la colinealidad**
   τ_c–ε (informe de P1 §6): parejas (N, v) con igual F_max y distinto τ_c, o la
   superficie lineal (armónica) forzada con las fuerzas por átomo f_k(t) guardadas cada paso.
7. Si las réplicas con ruido (C.7, ya preparadas) siguen teniendo sentido tras P1.
8. Commit y push de todo lo anterior.
