# Auditoría integral científica y computacional — `inelastic-rebound-md`

**Fecha:** 2026-10-15
**Alcance:** auditoría estática y documental, con comprobaciones numéricas de bajo
coste sobre datos ya existentes. No se lanzó ninguna simulación LAMMPS y no se
modificó ningún archivo preexistente (ni trayectorias, ni scripts, ni bitácora).

**Etiquetas de evidencia usadas en todo el documento**

| Etiqueta | Significado |
|---|---|
| **CONFIRMADO** | Respaldado por un archivo, o recalculado en esta auditoría |
| **PROVISIONAL** | Evidencia parcial, dependiente de parámetros o sin validar |
| **INFERIDO** | Interpretación razonable, no demostrada directamente |
| **NO VERIFICABLE** | Falta el dato, el entorno o la derivación |
| **CONTRADICCIÓN PENDIENTE** | Dos fuentes chocan y la causa no está determinada |

---

## 1. Resumen ejecutivo

El proyecto tiene dos líneas. **La línea 1** (partición energética del rebote:
α_CM, α_TB, α_surf, N_c, f_ball) está cerrada, con un manuscrito RBEF post-arbitraje.
Sus cifras centrales tienen cierre energético exacto por construcción
(`pair_modify shift yes`) y no forman parte de la pregunta activa. **La línea 2**
(¿sonido coherente o calor en la superficie?) es la activa. Su resultado vigente
es que el tiempo de decaimiento de la coherencia τ_th baja con la energía de
impacto, τ_th = A·ε^(−b) con b ≈ 0.27 (`docs/bitacora/00_pregunta_activa.md`, estado
2026-10-12).

La cadena numérica que produce b es **reproducible**: `scripts/ajustar_tau_th_7v.py`
reproduce byte a byte `data/outputs/activo/ajuste_tau_th_7v.log`. Las corridas
profundas conservan la energía (etotal + M·g·Z_cm constante a ~0.1 ε). El
proyecto documenta con honestidad sus limitaciones estadísticas: una trayectoria
por velocidad, significancia ~3σ con el estimador integral y 1–2σ con bola sólida.

**El hallazgo principal de esta auditoría es interpretativo, no numérico.** La
duración efectiva del pulso de contacto bola–superficie, medida en los mismos
`bounce.dat`, escala como ε^(−0.26), el mismo exponente que τ_th. El cociente
τ_th/τ_contacto no depende de v (exponente −0.03 a −0.006). Un medio **lineal**
excitado por un pulso más corto también produciría un τ_th más corto. Por tanto,
la H0 declarada (« τ_th independiente de v ») no es la nula adecuada, y b > 0 **no
discrimina** entre termalización anarmónica (H1) y respuesta elástica lineal con
una fuente que depende de v. Este hallazgo es exploratorio (elegí las definiciones
de duración después de ver los datos), pero con tres definiciones distintas el
patrón se mantiene.

El segundo hallazgo afecta al propio observable. C_amp(d) no resta la velocidad
media del anillo, y en un control sobre h28.15 la escala integral cambia por un
factor de 3 a 8 al restarla. ξ mide sobre todo cuánta energía hay en el movimiento
en fase de escala igual o mayor que el anillo, es decir, el contenido espectral de
la fuente. No está demostrado que sea una longitud de correlación «térmica frente a
coherente».

**Estado honesto:** existe un frente de energía balístico (confirmado) y un
decaimiento de ξ con la edad en anillos fijos (confirmado como dato). **No está
demostrado** que ese decaimiento sea termalización, ni que la onda sea de Rayleigh,
ni que su dependencia con v venga de la anarmonicidad. Los datos existentes
(7 trayectorias profundas, ~55 GB) bastan para decidir la primera de esas
cuestiones sin nueva MD.

---

## 2. Commit auditado y estado del repositorio

| Ítem | Valor |
|---|---|
| Ruta | `/mnt/simulaciones/investigacion/inelastic-rebound-md` |
| Rama activa | `claude/tau-th-censura-20260911` (no se cambió de rama) |
| Commit de referencia | `907396f96760af7506373542e45e487172c761e4` («docs: estado del arte, forma funcional correcta…») |
| Remoto | `origin https://github.com/fwasaff/inelastic-rebound-md` (fetch/push) |
| Ramas | `main`, `claude/tau-th-censura-20260911`, `origin/main` |
| Commits en la historia | 96 |

**Cambios preexistentes del usuario, sin confirmar (NO tocados por la auditoría):**

| Estado | Archivo | Relevancia |
|---|---|---|
| M | `docs/bitacora/00_pregunta_activa.md` | +368/−61 líneas: todo el «Estado — 2026-10-12» (b = 0.275, A.1, A.3, B.4, réplicas) **no está en git** |
| M | `lammps/in.bounce_cluster` | Añade `T_ball`, `T_surf`, `seed` (réplicas con ruido). Con los valores por defecto el comportamiento no cambia |
| M | `scripts/medir_coherencia_frente_estela.py` | Guarda `C_X` (C(d) de los anillos fijos). **De esto dependen A.1 y A.3** |
| M | `scripts/run_ondas_profunda.sh` | Opciones `--t-ball`, `--seed` |
| ?? | `scripts/ajustar_tau_th_7v.py`, `_7v_int.py`, `_7v_bloques.py`, `medir_fusion_bola.py`, `analizar_batch_*.sh`, `analizar_replicas.sh`, `run_noche_pipeline.sh`, `run_replicas_pipeline.sh`, `.claude/agents/revisor-critico.md` | **Todo el resultado vigente se produce con scripts sin seguimiento** |

Consecuencia: el resultado vigente (b = 0.275 ± 0.037, A.1, A.3, B.4) **no es
reproducible desde ningún commit**. Ver hallazgo H-06.

---

## 3. Inventario de archivos relevantes

### 3.1 Simulación (LAMMPS)

| Archivo | Uso | Estado |
|---|---|---|
| `lammps/in.bounce_cluster` | Input principal (rebote, ondas, losa profunda, esponja opcional, dump acotable) | Leído completo. Modificado sin confirmar |
| `lammps/in.bounce_reprod` | Reproducción Gutiérrez 2012 (create_atoms) | Línea 1, cerrada; no auditado en detalle |
| `lammps/in.bounce_viz`, `in.minimize_cluster` | Visualización / minimización del cúmulo | No auditado en detalle |
| `lammps/clusters/cluster_N{1,2,7,13,55,79,87}_{init,min}.dat` | Geometrías | Versionadas |

### 3.2 Ejecución

| Script | Qué lanza | Observación |
|---|---|---|
| `scripts/run_ondas_profunda.sh` | Losa Nx=Ny=80, Nz=40, `boundary s s f`, dump cada 50 pasos (0.25 τ) | Copia `table_repulsiva.txt` de `data/outputs/activo/ondas_N79_libre/` (no versionada; regenerable con `gen_tabla_repulsiva.py`) |
| `scripts/run_noche_pipeline.sh` (??) | h0 = 109, 10, 17, 140 | Produjo las 4 corridas nuevas |
| `scripts/run_replicas_pipeline.sh` (??) | Réplicas con ruido en la bola | **Preparado, no ejecutado** (no existen directorios `*rep*`) |
| `scripts/run.sh`, `scripts/analyze.sh` | `python -m python.runner …` | **Rotos**: `python/` se borró en `d180dde` (2026-06-27) |
| `run_reprod.sh`, `run_cluster_sweep.sh`, `run_orient_sweep.sh`, `run_Nc_dumps.sh`, `run_slab_test.sh`, `run_ondas_profunda_batch.sh` | Línea 1 / lotes | No auditados en detalle |

### 3.3 Análisis de la línea activa (cadena que produce b)

```
traj.lammpstrj (7.9 GB c/u) + bounce.dat
   └─ medir_coherencia_frente_estela.py  (M)  →  fig_coherencia_frente_estela.npz / fig_coherencia_Cd.npz
         └─ ajustar_tau_th_robusto.py: cargar(), v_impacto()       (versionado)
         └─ ajustar_tau_th_censurado.py: tobit(), tobit_boot()      (versionado)
               └─ ajustar_tau_th_7v.py        (??) → ajuste_tau_th_7v.log
               └─ ajustar_tau_th_7v_int.py    (??) → ajuste_tau_th_7v_int.log        (A.1)
               └─ ajustar_tau_th_7v_bloques.py(??) → ajuste_tau_th_7v_bloques*.log   (A.3)
   └─ medir_eco_fondo.py → eco_fondo.log  (ventana)
   └─ medir_fusion_bola.py (??) → medir_fusion_bola.log  (B.4)
```

Otros observables de la línea 2: `medir_frente_onda.py`, `medir_polarizacion_frente.py`,
`medir_anisotropia_eta.py` (η, retirado), `medir_chi_coherencia.py` (χ, sin
convergencia), `medir_longitud_correlacion.py`, `medir_coherencia_radial.py`,
`medir_pulso_contacto.py`, `medir_reflexion_borde.py`. Hay además 7 scripts
`render_video_*`/`render_*` (producto, no evidencia).

### 3.4 Datos (no versionados, presentes localmente)

| Ruta | Tamaño | Contenido |
|---|---|---|
| `data/outputs/activo/` | 68 GB | 7 corridas `ondas_N79_profunda_h{10,17,28.15,56.93,79.03,109,140}_zfull` (≈7.9 GB c/u, 1 036 919 átomos), más `ondas_N79_libre` (3.8 GB), `ondas_N79_grande` (925 MB) y otras |
| `data/outputs/terminado/` | 1.2 GB | Línea 1: `reprod_2012`, `cluster_N*`, `Nc_runs`, `cluster_orient`, `adhesion_N*`, `slab_test`, figuras |
| `data/outputs/retirado/` | 2 MB | Corrida con el bug de `units` en la esponja (trayectoria borrada a propósito) |

### 3.5 Documentación

`CLAUDE.md`, `README.md`, `data/outputs/INDEX.md`; `docs/bitacora/` (pregunta activa,
4 sesiones, guía de conceptos, ideas aparcadas); `docs/manuscrito/` (RBEF v2 activo,
4 notas, `historico/`); `docs/arbitraje/` (2 informes simulados + carta);
`docs/estado_del_arte/estado_del_arte.html`; `.claude/agents/` (5 agentes, uno sin
seguimiento).

### 3.6 Entorno

`/usr/bin/lmp` presente; Python con numpy 2.0.2, scipy 1.17.1, matplotlib 3.10.8,
setuptools 68.1.2. `python/` y `tests/` existen en disco **vacíos**.

---

## 4. Reconstrucción de la historia científica

| Período (commits) | Pregunta | Qué se hizo | Destino |
|---|---|---|---|
| 2026-04-02 → 05-09 (`8e4c013`…`a5abd40`) | Coeficientes de acomodación energética (EAC) de un proyectil sobre superficie térmica | Framework Python `python/` + `tests/`, barridos en T, ángulo | **Abandonado.** Borrado en `d180dde` (2026-06-27, «reenfocado en distribución de energía») |
| 2026-06-27 → 07-03 (`2dd9313`…`b9b1551`) | Reproducir Gutiérrez 2012; ¿cómo se reparte E₀ entre CM / bola / superficie? | `in.bounce_reprod`, `in.bounce_cluster`, sweep N, 4 canales | Línea 1 |
| 2026-07-03 (`carta_respuesta_referi.md`) | Reformulación tras el arbitraje simulado | Equipartición sobre la energía **disipada**: f_ball con N_c^ef ≈ 25 ± 8 | Manuscrito RBEF v2; cerrado salvo una ronda 3 |
| 2026-07 (reunión con Gonzalo) | Mandato: «estudiar la superficie, la onda de sonido y el calor». Hipótesis: frente coherente, estela térmica | Corridas `ondas_N79_grande` (periódica) y `_libre` | Origen de la línea 2 |
| 2026-08-03 → 08-09 | ¿Qué observable separa sonido de calor? | η (refutado: mide polarización), χ (sin plateau, factor 4.4), C_dir (retirado: ciego a la amplitud) → C_amp | Ventana de la losa fina (1.8 τ) < forzamiento (3.2 τ): no se puede medir nada |
| 2026-08-12/13 | Losa profunda Nz = 40 | 3 corridas `_zfull` (h28.15, 56.93, 79.03) | — |
| 2026-09-11 (`656713e`) | ¿τ_th depende de v? | Tobit con censura, potencia 73 % | b en v: −0.66 ± 0.30 (2.2σ) |
| 2026-10-11/12 (**sin confirmar**) | Test declarado de antemano τ = A·ε^(−b) | 4 corridas nuevas, A.1 (ξ integral), A.3 (bloques), B.4 (fusión) | b ≈ 0.27; 7.5σ (primer cruce), ~3σ (integral con bloques), 1–2σ (bola sólida) |
| 2026-10-13 (**sin confirmar**) | Réplicas independientes | Mecanismo `T_ball`/`seed` y cola preparada | No ejecutado |

**Transiciones de la pregunta:** (1) EAC → partición energética (junio); (2)
partición → propagación en la superficie (julio, motivada por el eco periódico
visto en `ondas_N79_grande`); (3) propagación → coherencia frente/estela (agosto);
(4) coherencia → **dependencia de τ_th con v** como discriminador de H1 (septiembre
y octubre). Los resultados de la línea 1 (N_c, f_ball) **no** se usan en la línea 2,
y así debe seguir siendo.

---

## 5. Pregunta científica activa y alternativas

**Pregunta registrada** (`00_pregunta_activa.md`, líneas 58–77): *¿La energía que
entra a la superficie es sonido coherente o calor, y dónde está la frontera?* Con
H1 (τ_th se acorta con v por anarmonicidad) frente a H0 (τ_th independiente de v).

**Problema de formulación (INFERIDO, apoyado en la comprobación de §8.2):** H0 no es
la nula de un medio lineal. En elasticidad lineal la forma del pulso radiado
depende de la historia temporal de la fuerza de contacto, y esa historia depende de
v (contacto no lineal de tipo Hertz, más deformación de la bola). Una nula correcta es:

> **H0′:** la superficie responde linealmente; τ_th(v) solo hereda la dependencia
> de la escala temporal de la fuente, τ_th ∝ τ_c(v).

**Pregunta activa provisional propuesta:**

> *Tras normalizar por la escala temporal de la fuente, ¿queda alguna dependencia
> de la pérdida de coherencia con la amplitud de impacto que no explique la
> respuesta elástica lineal?*

Justificación: es la única versión que separa la anarmonicidad (H1) de la
cinemática de la fuente, y se puede contestar con los `.npz` y `bounce.dat`
existentes. Siguen abiertos el estimador de coherencia (§7) y la identificación del
modo de onda (§6.4).

---

## 6. Auditoría del modelo físico y de LAMMPS (`lammps/in.bounce_cluster`)

### 6.1 Modelo

| Aspecto | Implementación | Evaluación |
|---|---|---|
| Unidades | `units lj` | OK |
| Red | `lattice fcc $(4/a0³)` con a0 = 1.5496 → ρ* = 1.0742 | OK (nota correcta en CLAUDE.md) |
| Potencial | LJ 12-6, rc = 2.5σ, `pair_modify shift yes`; bola–superficie con tabla repulsiva (c_ps = 0) | OK. Shift: no cambia fuerzas, cierra el balance (CONFIRMADO en el código) |
| Bola | N = 79, pre-minimizada, tipo 2 | OK |
| Losa profunda | 80×80×40 celdas → 123.97 × 123.97 × 61.98 σ, 1 036 840 átomos de superficie | CONFIRMADO (`lammps.log`: «Created orthogonal box … 61.984») |
| Fondo | 2 celdas (z ≤ 3.10σ) con `setforce 0` → pared rígida, R = 1 | Reflexión total por construcción |
| Laterales | `bc_xy = s` → bordes libres; R ≈ 1 medido (`medir_reflexion_borde.py`) | Reflejan; no absorben |
| Integrador | NVE, dt = 0.005 τ, sin termostato | OK |
| Estado inicial | Superficie minimizada a T = 0 (etol = 0, ftol = 1e-8), `velocity all set 0` | Superficie **atérmica**: «calor» significa aquí desorden generado por el impacto, no un baño |
| Gravedad | Solo sobre la bola | OK |
| Paredes | `wall/reflect zlo` en `mobile_surf` y en `ball` | Irrelevantes en la ventana |
| Contador de pasos | `reset_timestep 0` tras minimizar | Correcto; el análisis usa t − t_imp |

### 6.2 Conservación de la energía (CONFIRMADO en esta auditoría)

`etotal` del termo **no incluye** la energía de `fix gravity` (no hay `fix_modify
energy yes`). Por eso `etotal` crece en M·g·Δh (por ejemplo, +249 ε en h140).
Sumando la columna `v_UF` (= M g Z_cm):

| h0 | max − min de (etotal + UF) a lo largo de la corrida |
|---|---|
| 10 | 0.101 ε |
| 17 | 0.110 ε |
| 28.15 | 0.104 ε |
| 56.93 | 0.137 ε |
| 79.03 | 0.126 ε |
| 109 | 0.155 ε |
| 140 | 0.144 ε |

Ese ~0.1 ε coincide con la resolución de impresión de un total de ~7.6×10⁶ ε. Es
<1 % de E₀ incluso en h10 (E₀ ≈ 17 ε). La integración NVE es estable.

### 6.3 Definición del impacto y del contacto

- t_imp = instante del mínimo de Z_cm (`leer_dump.t_impacto`). No es el primer
  contacto: cae aproximadamente a mitad del pulso de fuerza. Como todas las edades
  se miden respecto de la recta del frente, esto solo desplaza el origen.
- v_imp = max|Vcmz| para t ≤ t_imp (`ajustar_tau_th_robusto.v_impacto`). OK.
- «Duración de contacto» en `ajustar_tau_th_7v.contacto()`: tiempo con |Uc| > 1e-9,
  colas incluidas. Es tosco (la bitácora lo reconoce). Mis estimadores alternativos
  están en §8.2.

### 6.4 Velocidades de onda e identificación del modo

- **c_L = 8.28 σ/τ** se usa en 6 scripts y en la bitácora como «longitudinal de
  volumen». **No hay derivación en el repositorio**: no aparece en
  `equiparticion_y_virial.tex` (la bitácora lo atribuye a ese archivo) y solo
  figura tabulado en `GUIA_conceptos.md:63`. **NO VERIFICABLE.** Tampoco hay
  constantes elásticas (C11, C12, C44), ni c_T, ni c_R calculadas para este cristal
  LJ (rc = 2.5, con shift).
- **«Rayleigh»:** la bitácora (líneas 366–370) llama «firmas independientes de
  onda de Rayleigh» a v_frente = 4.76 σ/τ y ρ_a = 1.71, medidos en
  `ondas_N79_libre`. Esa losa tiene **4.65σ móviles frente a λ ≈ 17σ**: es una
  placa delgada, cuyo modo dominante es flexural (Lamb A0, dispersivo), no una onda
  de Rayleigh (que exige espesor ≫ λ). **INFERIDO (física estándar), alta
  confianza.** En las losas profundas el frente va a **5.66–6.18 σ/τ** (§9),
  distinto de 4.76 y creciente con v. La identificación del modo en las corridas
  que sostienen b **no está hecha**.
- La velocidad del frente es la de un **umbral** (el bin más externo con KE ≥ 15 %
  del pico). Que crezca con v (5.66 → 6.18) es lo esperable de un umbral sobre un
  pulso más intenso: no es una velocidad de fase ni de grupo.

### 6.5 Atribución de la energía

Con c_ps = 0 los canales están bien definidos (VB = PE_bola − ½Uc; Uc por `group/group`).
En la línea 2 la «energía térmica» **no está definida**: se usa ξ, no una
temperatura. T_eff = 2T_B/(3N−3) solo se aplica a la bola, y en un único instante.
Ninguna magnitud de la superficie se ha llamado temperatura con una definición que
reste el flujo local, salvo χ, que no converge.

---

## 7. Auditoría matemática de los observables

### 7.1 C_amp(d) y ξ — `scripts/medir_coherencia_frente_estela.py`

**Definición exacta** (líneas 110–135, 138–152, 167–176):

1. Capa = átomos tipo 1 con z > z_top − 0.5 (un solo plano atómico (001), separación
   entre vecinos 1.096σ).
2. Velocidades en **base cilíndrica local** de cada átomo:
   V_i = (v_ρ, v_φ, v_z) respecto del centro de impacto (cx, cy).
3. C(d) = Σ_{pares en bin d} V_i·V_j / Σ |V_i||V_j|, bins de 0.25σ hasta
   dmax = 15σ, bin válido si tiene ≥ 200 pares. **Sin restar media.**
4. ξ₁ = primer cruce de 1/e, interpolado linealmente. Si el primer bin válido ya
   está por debajo, devuelve d[0] = 1.125 (censura).
5. ξ_int (A.1) = ∫ C dd por trapecio sobre los bins válidos, hasta 15σ.
6. Regiones: frente móvil [r_f − 10, r_f], estela [5, r_f − 10], y **tres anillos
   fijos** [15, 25], [30, 40], [40, 50]σ. **Solo los anillos fijos entran en τ_th.**

| Pregunta de la auditoría | Respuesta | Estado |
|---|---|---|
| ¿Normalización correcta? | Acotada en [−1, 1] por Cauchy–Schwarz, pero es un **cociente de sumas**, no una función de correlación normalizada (no hay C(0) = 1, no hay varianza ni resta de media). Es un estimador de «coseno medio ponderado por amplitud» | CONFIRMADO (código) |
| ¿Velocidades casi nulas? | Pesan ∝ ‖v_i‖·‖v_j‖, así que no dominan. Pero si todo el anillo está casi quieto (edad tardía), C lo dominan los pocos átomos más rápidos y el cociente es ruidoso. El suelo `1e-30` solo evita dividir por cero | CONFIRMADO (código) |
| ¿Selección del frente/estela? | Umbral del 15 % del pico **global** de KE(r), incluido el cráter. r_f depende del umbral y de la amplitud. El frente móvil no entra en τ_th | CONFIRMADO |
| ¿Ancho del frente/anillo? | 10σ fijo, menor que λ ≈ 17σ. Un pulso de longitud c·τ_c ≈ 6×2 ≈ 12σ tarda ~(10 + 12)/6 ≈ 3.7 τ en atravesar el anillo, **del mismo orden que τ_th** | INFERIDO (aritmética) |
| ¿Umbral energético? | Solo afecta a r_f y, a través de la recta, al eje de edad. Sensibilidad no medida | NO VERIFICADO |
| ¿Estabilidad del primer cruce? | Cuantizado por las capas de la red. 20–35 % de puntos censurados; saltos espurios (2.1 → 8.78σ) documentados en el propio script | CONFIRMADO (bitácora + código) |
| ¿Dependencia del rango de d? | ξ_int depende de dmax: en h28.15, t = 4.95 τ, ξ_int vale 5.89σ con dmax = 15 y 2.61σ con dmax = 6 | **CONFIRMADO en esta auditoría** |
| ¿Bases cilíndricas distintas por átomo? | Sí: V_i·V_j en bases locales = v_i·R(φ_i − φ_j)v_j («transporte paralelo» azimutal). Es una elección de simetría defendible para un campo axisimétrico, pero C deja de ser invariante por traslación y Bochner no se aplica sin más | CONFIRMADO (código) |
| ¿Importa en la práctica? | **Poco.** Base local frente a cartesiana: ξ₁ idéntico a ±0.01 y ξ_int a ±0.15 en 4 frames de h28.15 (v_z domina: rms v_z/v_ρ ≈ 1.5–3.6) | **CONFIRMADO en esta auditoría** (1 corrida, 1 anillo) |
| ¿Restar la media del anillo? | **Cambia mucho el resultado** (tabla abajo) | **CONFIRMADO en esta auditoría** |

**Control ejecutado** (anillo [15, 25]σ, h28.15, n ≈ 1040 átomos; script en
`/tmp/claude-1000/-mnt-simulaciones-investigacion-inelastic-rebound-md/c52e6ab1-9c57-4565-9a91-be45b6a10420/scratchpad/base_check.py`):

| t − t_imp | ξ₁ local | ξ₁ local − media | ξ_int local | ξ_int local − media | ⟨v_z⟩ anillo |
|---|---|---|---|---|---|
| 2.45 | 2.88 | 2.06 | 3.01 | 0.37 | −0.0062 |
| 3.45 | 1.86 | 1.75 | 2.05 | 0.49 | −0.0009 |
| 4.95 | 2.10 | 1.58 | **5.89** | 0.81 | +0.0061 |
| 6.95 | 1.12 (censurado) | 1.12 | −0.05 | −0.11 | −0.0002 |

**Lectura.** ξ_int lo domina el movimiento **en fase** del anillo entero (escalas ≥
10σ). No es monótono en el tiempo: sube a 5.89σ después de que pasa el frente. Al
restar la media cae a 0.4–0.8σ. El observable mide principalmente **la fracción de
energía cinética en modos de longitud de onda ≥ el tamaño del anillo**, es decir,
el contenido espectral de baja frecuencia del campo local. Ese contenido lo fija el
espectro de la fuente (§8.2). **PROVISIONAL:** es un solo anillo de una sola corrida.

**Qué permite sostener:** que el campo de velocidades de la capa superior pierde
correlación espacial a medida que el pulso principal se aleja de un anillo fijo
(dato robusto).
**Qué NO permite sostener:** que ξ sea una longitud de coherencia en sentido
estadístico, que su caída sea termalización, o que ξ₀ mida «la coherencia con la
que nace el frente». ξ₀ no es monótono en v: 4.71, 2.78, 2.69, 5.03, 4.89, 4.44,
4.05 σ (primer cruce, `ajuste_tau_th_7v.log`).

**Validaciones necesarias** (ninguna requiere MD):
(a) campos sintéticos con respuesta conocida: onda circular pura con λ conocida,
onda + ruido gaussiano, ruido puro. ¿Qué ξ devuelve cada uno con estos anillos y
bins?; (b) variante con la media restada y variante con el anillo de 5/10/15σ;
(c) test de Bochner (A.2, pendiente); (d) sensibilidad de la edad al umbral del
15 % (10 %, 20 %, 30 %).

### 7.2 τ_th — ajuste Tobit (`ajustar_tau_th_censurado.py`)

Modelo: ξ(edad) = piso + (ξ₀ − piso)·e^(−edad/τ), piso = a_red = 1.096 (fijo),
censura a la izquierda en L = 1.125, σ libre, recorte iterativo de 3σ en los puntos
no censurados, bootstrap de 600 réplicas. Implementación correcta para su propósito
(CONFIRMADO, leído). Observaciones:

- **Cobertura de edades desigual** (CONFIRMADO en esta auditoría). Excluir los frames
  con r_f saturado (t − t_imp ≳ 8.75–9.3 τ) deja edad_max ≈ 5.3–5.9 τ en el anillo de
  25σ, ≈ 2.8–3.5 τ en el de 40σ y **≈ 1.1–1.8 τ en el de 50σ**. Toda la información
  más allá de ~3.5 τ sale de **un solo anillo**. El «colapso multi-anillo» solo se
  comprueba en las edades tempranas.
- La recta del frente que define la edad se ajusta con c = 5.66–6.18 σ/τ y una
  intersección de 8.6 → 4.0σ, que **dependen de v** (§9). No está medido su efecto
  sobre τ.
- La potencia de `ajustar_tau_th_censurado.py --potencia` sigue fijada a 3 alturas
  (`np.full(3, …)`, línea 233) y a una recta en v. No sirve para el modelo de 7 v
  (la bitácora lo reconoce, C.5).
- Con L = 8, entre el 25 y el 35 % de las réplicas por bloques se descartan
  (`ajustar_tau_th_7v_bloques.py`). Eso recorta la cola y probablemente
  **subestima σ_b** (la bitácora lo reconoce).

### 7.3 Otros observables (lectura de las docstrings y del código clave)

| Observable | Script | Mide realmente | Estado en el proyecto |
|---|---|---|---|
| r_frente(t), exponente p | `medir_frente_onda.py` | Posición del bin más externo sobre el 15 % del pico de KE | p ≈ 1: el frente de **energía** es balístico (CONFIRMADO en el registro; depende del umbral) |
| η (anisotropía radial 3D) | `medir_anisotropia_eta.py` | Polarización, no coherencia | Retirado (correlación de 0.9989 con la predicción de ρ_a) |
| ρ_a = rms v_z / rms v_ρ | `medir_polarizacion_frente.py` | Elipticidad en el frente | 1.71 ± 0.62, **solo en la losa fina** |
| χ = E_coh/(E_coh + E_term) | `medir_chi_coherencia.py` | Fracción de flujo por celda | Sin plateau (factor 4.4 con el tamaño de celda). No reportable |
| C_dir (versores) | `medir_longitud_correlacion.py` | Alineación ciega a la amplitud | Retirado (objeción 8) |
| Textura KE(r) | `medir_coherencia_radial.py` | Residuo del perfil suavizado | Cualitativo |
| τ_c, ω_dom | `medir_pulso_contacto.py` | FWHM de Uc(t) y su espectro | 2.10 τ en `ondas_N79_libre`. **No se ha corrido sobre las 7 corridas profundas** |
| Eco de fondo | `medir_eco_fondo.py` | Ver §9 | **Estimador de retorno defectuoso** |
| R lateral | `medir_reflexion_borde.py` | Fracción de energía dentro de R frente a fracción de área | R ≈ 1 |
| S(t), g(r) de la bola | `medir_fusion_bola.py` (??) | Supervivencia de enlaces < 1.35σ | Indicador cualitativo; sin discontinuidad |

**Distinciones físicas que el registro no siempre mantiene:**
- «Frente de energía balístico» ≠ «onda de Rayleigh demostrada» (§6.4).
- «C_amp > 0 en varios σ» ≠ «coherencia de fase»: un anillo que se mueve en bloque da
  C > 0 sin que haya fase que medir (§7.1).
- «ξ cae con la edad» ≠ «termalización»: el pulso sale del anillo (§8.2).
- «T_eff» de la bola ≠ temperatura de la superficie.

---

## 8. Trazabilidad de resultados

### 8.1 Tabla de trazabilidad

| Afirmación o resultado | Fuente primaria | Método | Evidencia disponible | Estado |
|---|---|---|---|---|
| τ_th(7 v), primer cruce: 2.43…1.18 τ; b = 0.275 ± 0.037 | 7 × `fig_coherencia_frente_estela.npz` + `bounce.dat` | `ajustar_tau_th_7v.py` (??) | Re-ejecutado en esta auditoría: **salida idéntica** a `ajuste_tau_th_7v.log` | **CONFIRMADO (reproducible)**; scripts sin seguimiento |
| b_int = 0.268 / 0.280 ± 0.066 (A.1) | 7 × `fig_coherencia_Cd.npz` (generados por el script **M**) | `ajustar_tau_th_7v_int.py` (??) | Log presente; cifras de la bitácora = log | CONFIRMADO contra el log (no re-ejecutado) |
| b con bloques L = 4/8: ~3.0–3.2σ (A.3) | ídem | `ajustar_tau_th_7v_bloques.py` (??) | Log presente | CONFIRMADO contra el log; σ_b probablemente optimista |
| «Bola sólida»: integral 1.1–1.9σ | ídem | ídem, subconjunto exploratorio | Log `_solido` | CONFIRMADO contra el log; exploratorio declarado |
| b > 0 ⇒ firma de H1 (anarmonicidad) | — | Interpretación | **τ_th ∝ τ_c(v)** (§8.2) | **NO SOSTENIDO**: hay una explicación alternativa lineal sin descartar |
| ξ_amp = 2.12σ, «sin estructura más allá de 2 vecinos» | `ondas_N79_libre` | C_amp, losa fina | Ventana inválida (lo dice la bitácora) | PROVISIONAL / obsoleto |
| ξ = 3.38σ («números firmes», bitácora l. 372) | `sesiones/2026-08-09.md:95` | **Estimador de dirección** (retirado por la objeción 8) | — | **Inconsistencia documental**: sigue en «números firmes» |
| v_frente = 4.76σ/τ, ρ_a = 1.71: «Rayleigh» | `ondas_N79_libre` | Umbral de KE; rms | Losa de 4.65σ ≪ λ | **INFERIDO como incorrecto** (régimen de placa) |
| c_L = 8.28σ/τ | `GUIA_conceptos.md:63` | Sin derivación | — | **NO VERIFICABLE** |
| «Eco de fondo vuelve a 11.2 / 14.0 / 10.5 τ» | `eco_fondo_zfull_0712.log` | `argmax` del plano superior después de t_bot | En h79.03: t_bot = 10.25, «retorno» = 10.50 τ (un frame después) | **Artefacto del estimador** (§9) |
| Ventana limpia 13.85 τ | `medir_eco_fondo.py` l. 101 | **2·espesor/8.28 (teórico, no medido)** | Depende de c_L no verificado | PROVISIONAL |
| Frontera sólido/líquido de la bola entre v = 1.67 y 1.99 | `medir_fusion_bola.log` | S(t), g(r), T_eff | Log presente | PROVISIONAL (indicador cualitativo, sin umbral previo) |
| Conservación NVE en las corridas profundas | `lammps.log` × 7 | etotal + v_UF | Calculado en esta auditoría | **CONFIRMADO** |
| N_c^ef ≈ 25 ± 8 | `carta_respuesta_referi.md:43` | Ajuste de f_ball con N_c constante | No re-ejecutado | PROVISIONAL (línea 1, fuera de alcance) |
| N_c^geom ≈ 45–90, N_c^part ≈ 300–410 | `medir_Nc.py` sobre `Nc_runs/` | Huella geométrica / razón de participación | No re-ejecutado | PROVISIONAL (línea 1) |
| «Nc_eff ~169–258; predicción Nc = 290 ✓» | `CLAUDE.md:104–114, 239` | Fórmula antigua sobre α_TB/E₀ | Superada por la reformulación del 2026-07-03 | **Inconsistencia documental** (no es contradicción física: son definiciones distintas) |

**Sobre «decenas frente a centenas» en N_c.** No es una contradicción. Son tres
cantidades con definiciones distintas, y la carta de respuesta
(`carta_respuesta_referi.md:78–88`) las separa explícitamente: N_c^ef (capacidad
neta en el balance de energía disipada, ~25), N_c^geom (átomos a menos de 2.5σ,
~45–90) y N_c^part (razón de participación de la KE, ~300–410). El «N_c ≈ 290»
antiguo coincidía por accidente con N_c^part. Lo que sí hay es una **inconsistencia
documental**: `CLAUDE.md` sigue mostrando la tabla del sweep con N_c^eff ≈ 169–258 y
la predicción N_c = 290 marcada «✓», junto al párrafo que la invalida.

### 8.2 Comprobación clave: τ_th frente a la duración del pulso de contacto

Script en `/tmp/claude-1000/-mnt-simulaciones-investigacion-inelastic-rebound-md/c52e6ab1-9c57-4565-9a91-be45b6a10420/scratchpad/pulso.py`.
Solo lee `bounce.dat` (columna Uc, impresa cada 0.1 τ). τ₁ = primer cruce (Tobit),
τ_I = integral (piso de los datos), ambos de los logs del proyecto.

| h0 | v | FWHM(Uc) [τ] | dur_ef = (∫Uc)²/∫Uc² [τ] | dur_1 % [τ] | τ₁ | τ_I | τ₁/dur_ef | τ_I/dur_ef |
|---|---|---|---|---|---|---|---|---|
| 10 | 0.597 | 3.0 | 3.69 | 5.5 | 2.43 | 4.07 | 0.66 | 1.10 |
| 17 | 0.849 | 2.2 | 3.36 | 5.2 | 2.47 | 4.72 | 0.73 | 1.40 |
| 28.15 | 1.140 | 1.9 | 2.70 | 4.2 | 1.76 | 3.38 | 0.65 | 1.25 |
| 56.93 | 1.672 | 1.2 | 2.29 | 3.7 | 1.29 | 2.91 | 0.56 | 1.27 |
| 79.03 | 1.986 | 0.9 | 2.05 | 3.4 | 1.22 | 2.54 | 0.60 | 1.24 |
| 109 | 2.346 | 1.0 | 1.86 | 3.0 | 1.15 | 2.12 | 0.62 | 1.14 |
| 140 | 2.667 | 0.9 | 1.72 | 2.7 | 1.18 | 2.06 | 0.69 | 1.20 |

| Duración | Exponente en ε | corr(log τ₁, log dur) | Exponente de τ₁/dur | Exponente de τ_I/dur |
|---|---|---|---|---|
| FWHM (resolución 0.1 τ) | −0.43 | 0.96 | +0.13 | +0.16 |
| dur_ef | **−0.26** | 0.97 | **−0.03** | **−0.01** |
| dur_1 % | −0.24 | 0.96 | −0.06 | −0.03 |

**Lectura.** b ≈ 0.27 coincide con el exponente de la duración del pulso (0.24–0.26
con las dos medidas más estables). Tras normalizar, el exponente residual es
compatible con cero, dentro de la incertidumbre de b (σ_b = 0.04–0.10). Esto **no
prueba** que τ_th sea cinemático, pero **impide** atribuir b > 0 a la anarmonicidad
sin un control lineal. **Estado:** la coincidencia numérica está CONFIRMADA; la
interpretación causal es INFERIDA; el análisis es **exploratorio y post hoc** (yo
elegí las definiciones de duración después de ver los datos). Falta: incertidumbre
del exponente residual, una definición declarada de antemano (por ejemplo, la
fuerza de contacto F(t) = M·dVcmz/dt + M·g, exacta desde `bounce.dat`) y un control
lineal (§12).

---

## 9. Ventana temporal, reflexiones y escalas

| Escala | Valor | Fuente | Estado |
|---|---|---|---|
| Duración del pulso de contacto | 1.7–3.7 τ (dur_ef), baja con v | §8.2 | CONFIRMADO |
| Dump | cada 0.25 τ | `run_ondas_profunda.sh` (`dump_freq 50`) | CONFIRMADO |
| Llegada del frente al borde lateral (r_f saturado) | t − t_imp = 8.75–9.30 τ | `.npz`, recalculado | CONFIRMADO |
| Velocidad del frente (recta sin saturados) | 5.66 → 6.18σ/τ, crece con v | ídem | CONFIRMADO |
| Llegada del máximo de KE al plano de fondo | ≈ 9.8–10.8 τ (c implicada 5.5–6.0σ/τ) | `eco_fondo.log` | CONFIRMADO (es el máximo de energía, no el precursor P) |
| «Retorno del eco» | 10.5–14.0 τ en la bitácora | `medir_eco_fondo.py:87` | **Artefacto**: `argmax` del plano superior en el primer frame posterior a t_bot (10.50 = 10.25 + 0.25 en h79.03); si la serie decae, devuelve el frame siguiente |
| Ida y vuelta P «teórica» | 13.85 τ | 2 × 57.3 / 8.28 | Depende de c_L (NO VERIFICABLE) |
| Precursor P reflejado en el borde lateral, sobre el anillo de 50σ | ≈ (62 + 12)/8.28 ≈ 8.9 τ | Estimación propia | INFERIDO; justo en el límite de la ventana usada |

**Conclusiones sobre la ventana:**
1. La restricción efectiva **no es el eco de fondo**, sino la llegada del frente al
   borde lateral (~8.75 τ), que el análisis ya excluye (objeción 11). El límite de
   13.85 τ del fondo no se mide; se supone.
2. La «objeción 9 — CERRADA por medición» se apoya en parte en tiempos de retorno
   que **no son retornos**. La conclusión práctica (ventana mayor que el
   forzamiento) probablemente se mantiene, porque ~8.75 τ > 3.7 τ, pero la frase
   «medido en las tres alturas» no está respaldada.
3. Profundizar la losa no resuelve lo lateral: con la caja de 124σ y anillos hasta
   50σ, las edades útiles en los anillos externos son < 2 τ.
4. **Muestreo.** 0.25 τ resuelve evoluciones espaciales lentas (τ_th ≈ 1–5 τ: entre
   4 y 20 frames por τ_th), pero no resuelve frecuencias fonónicas (ω_D ≈ 33 τ⁻¹ →
   periodo 0.19 τ). Los observables de un solo instante (C(d) en un frame) no
   sufren aliasing. Cualquier análisis espectral temporal (SED, coherencia
   temporal) sí lo sufriría.
5. **Contenido espectral de la fuente.** Al acortarse el pulso con v, sube la
   frecuencia dominante inyectada. Eso cambia, a la vez, la dispersión de red que
   sufre el pulso (más fuerte cerca del borde de zona) y la fracción de energía de
   longitud de onda menor que el anillo. Ambos efectos son **lineales** y reducen ξ
   más deprisa a alta v.

---

## 10. Reproducibilidad y calidad del software

| # | Problema | Evidencia | ¿Impide ejecutar? |
|---|---|---|---|
| S1 | El resultado vigente depende de 10 archivos sin confirmar | `git status` (§2) | **Sí, desde git**: un clon no puede reproducir b = 0.275 ni A.1/A.3/B.4 |
| S2 | `build-backend = "setuptools.backends.legacy:build"` no existe | `import setuptools.backends` → `ModuleNotFoundError` (setuptools 68.1.2) | Sí, `pip install .` falla. No afecta a los scripts sueltos |
| S3 | `rebound-md = "python.runner:main"`, `testpaths = ["tests"]`, `coverage source = ["python"]`: el paquete y los tests se borraron en `d180dde` | `git log --diff-filter=D` | Sí, para `run.sh`/`analyze.sh`/pytest. No afecta a la línea activa |
| S4 | Dependencias no declaradas: `scipy` (Tobit, señales), `ovito` (render). `numpy>=1.24` declarado, pero `np.trapezoid` (`ajustar_tau_th_7v_int.py`) exige numpy ≥ 2.0 | grep de imports | Puede fallar en un entorno nuevo |
| S5 | Rutas relativas a la raíz (`BASE = "data/outputs/activo/…"`), sin comprobar el cwd | `ajustar_tau_th_robusto.py:38` | Falla si se llama fuera de la raíz |
| S6 | `run_ondas_profunda.sh` copia la tabla desde `data/outputs/activo/ondas_N79_libre/` (no versionada) | línea `TABLE_SRC` | Falla en un clon limpio; regenerable con `gen_tabla_repulsiva.py` |
| S7 | `medir_coherencia_frente_estela.py:297` imprime **literalmente** «semivida … = edad ~2.0-2.5 tau» para cualquier corrida | código | No impide ejecutar, pero **induce a error**: la bitácora del 09-11 tabula «~2.0–2.5 τ» idéntico en las 3 alturas |
| S8 | `medir_coherencia_frente_estela.py:264` sigue ajustando `pend, inter` **con** los frames saturados (objeción 13). La corrección vive solo aguas abajo (`cargar()`) | código | No para τ_th; sí para el «colapso» que imprime el propio script y para el `pend` guardado en el `.npz` |
| S9 | `medir_eco_fondo.py:87`: estimador de retorno defectuoso | §9 | No; produce números sin significado |
| S10 | `medir_fusion.py` con rutas fijas a `Nc_runs/` | bitácora l. 130 | Sí, para las corridas profundas (lo cubre `medir_fusion_bola.py`) |
| S11 | `README.md`: «~150 líneas» para `in.bounce_cluster` (tiene 317); no menciona la línea 2 ni su cadena | lectura | Documental |
| S12 | `CLAUDE.md`: rama activa obsoleta (`claude/review-lammps-project-hra1A`), estructura sin la línea 2, tabla de N_c antigua con «✓», «α_TB ≈ 0.22 constante» (la tabla N = 79 da 0.197–0.319) | lectura | Documental, pero es el contexto que cargan los agentes |
| S13 | Bitácora: «números firmes» incluye ξ = 3.38σ (estimador retirado) y la identificación «Rayleigh» de la losa fina | l. 366–372 | Documental |
| S14 | Sin pruebas automatizadas de ningún estimador | `tests/` vacío | — |
| S15 | Determinismo: `rng = default_rng(0)` en el submuestreo; los anillos fijos (~1040–2360 átomos) no llegan a `max_atomos = 3000`, así que no se submuestrean | código + recuento | OK |

---

## 11. Limitaciones de los datos disponibles

1. **Una trayectoria determinista por velocidad** (`velocity all set 0`). Las
   barras de τ_th son de bootstrap intra-trayectoria. Las réplicas (C.7) están
   preparadas y no ejecutadas.
2. **Losa inicial a T = 0.** No existe un estado térmico de referencia para la
   superficie. «Termalización» solo puede significar el paso hacia una distribución
   desordenada generada por el propio impacto.
3. **Dumps cada 0.25 τ**, solo desde ~2 τ antes del impacto. No hay datos de
   frecuencia fonónica.
4. **Sin las constantes elásticas del cristal** (c_L, c_T, c_R): no es posible
   identificar modos a partir de los tiempos de llegada.
5. **Sin una corrida lineal de referencia** (por ejemplo, la misma geometría con
   amplitud ×10⁻² o un modelo armónico con la fuerza de contacto medida).
6. **Edades > 3.5 τ: un solo anillo.**
7. **La bola está degradada para v ≥ 1.99**: tres de los siete puntos tienen una
   fuente cualitativamente distinta.
8. Las trayectorias de `ondas_N79_esponja_v2` se borraron (correcto; bug documentado).
9. El estado del arte (`estado_del_arte.html`) no tiene enlaces DOI recuperables
   por grep. Hay atribuciones pendientes de verificar (ver §13).

---

## 12. Hallazgos ordenados por severidad y plan de acción

### 12.1 Hallazgos

| ID | Severidad | Tipo | Hallazgo | Evidencia | Consecuencia | Acción propuesta | Esfuerzo / datos |
|---|---|---|---|---|---|---|---|
| H-01 | **Crítica** | Riesgo metodológico | τ_th ∝ duración del contacto; b ≈ exponente de τ_c(v). La H0 declarada no controla la escala temporal de la fuente | §8.2 | La afirmación «b > 0 es un resultado a favor de H1» no está justificada | Prioridad 1 (§12.2) | ~1 día, sin MD |
| H-02 | **Alta** | Riesgo metodológico | C_amp/ξ sin restar media; dominado por el movimiento en fase de escala ≥ anillo; dependiente de dmax; ξ₀ no monótono | §7.1 | ξ no está validado como longitud de coherencia; τ_th hereda esa ambigüedad | Prioridad 2 | 1–2 días, sin MD |
| H-03 | **Alta** | Riesgo estadístico (ya reconocido) | 1 trayectoria por v; σ_b de bloques con un 25–35 % de réplicas descartadas; integral ~3σ, bola sólida 1–2σ | logs A.3, B.4 | La significancia es frágil incluso sin H-01 | Réplicas (C.7) **solo después** de P1–P2 | 8.5 h de CPU (ya estimado) |
| H-04 | **Alta** | Interpretación física | Modo de onda no identificado; «Rayleigh» viene de una placa de 4.65σ; c_L = 8.28 sin derivación | §6.4 | No se puede afirmar «onda de Rayleigh» ni usar c_L para fijar ventanas | Calcular C11, C12, C44 (cálculo estático pequeño) → c_L, c_T, c_R; comparar con los tiempos de llegada | Minutos de CPU; **requiere autorización** (LAMMPS) |
| H-05 | **Media** | Error confirmado (estimador) | `medir_eco_fondo.py` no mide un retorno; las cifras de 10.5–14.0 τ no son ecos | §9 | La objeción 9 está «cerrada» con evidencia que no es la que dice | Reescribir el estimador (máximo del plano superior en una ventana alrededor de t_bot + espesor/c) o eliminar la afirmación | Horas |
| H-06 | **Media** | Reproducibilidad | El resultado vigente depende de código sin confirmar | §2 | Ningún commit reproduce el estado de la bitácora | **El usuario** decide si confirma esos archivos (la auditoría no los toca) | Minutos |
| H-07 | **Media** | Error confirmado (salida engañosa) | Semivida impresa como texto fijo «~2.0–2.5 τ» | `medir_coherencia_frente_estela.py:297` | Contribuyó a leer «la semivida no depende de v» el 09-11 | Quitar o calcular | Minutos |
| H-08 | **Media** | Riesgo metodológico | Fuente cualitativamente distinta para v ≥ 1.99 (bola degradada) | B.4 | Mezcla dos regímenes en un solo exponente | Ya documentado; integrar en P1 (normalizar por τ_c también cubre esto en parte) | — |
| H-09 | **Media** | Software | `pyproject.toml` inválido; `run.sh`/`analyze.sh` rotos; dependencias no declaradas | §10 S2–S4 | Un tercero no puede instalar ni ejecutar el flujo documentado | Arreglar el backend, quitar `[project.scripts]`/pytest/coverage huérfanos, declarar scipy y numpy ≥ 2 | Minutos (corrección documental/configuración) |
| H-10 | **Baja** | Inconsistencia documental | CLAUDE.md, README y bitácora con cifras superadas (N_c 169–258 «✓», ξ = 3.38, rama, «Rayleigh») | §10 S11–S13 | Confusión para agentes y lectores | Actualizar al cerrar P1 | Minutos |
| H-11 | **Baja** | Riesgo menor | Base cilíndrica local: efecto pequeño (comprobado en 1 anillo y 1 corrida) | §7.1 | Ninguna inmediata | Repetir el control en el anillo de 50σ y en h140 | Minutos |
| H-12 | **Baja** | Riesgo menor | Cobertura de edades desigual por anillo | §7.2 | El colapso multi-anillo solo se comprueba en edades tempranas | Reportar n por anillo y edad | Minutos |

### 12.2 Plan de acción — tres prioridades (sin MD nueva)

**P1. ¿Sobrevive alguna dependencia de τ_th con v tras normalizar por la fuente?**
- *Declarar antes de mirar:* escala de la fuente τ_c = duración efectiva de la fuerza
  de contacto F(t) = M·dVcmz/dt + M·g (exacta desde `bounce.dat`), definida como
  (∫F)²/∫F². Modelo: τ_th/τ_c = A′·ε^(−b′). Test: b′ ≠ 0, con los mismos estimadores
  y la misma ventana.
- *Además:* reescalar la edad por τ_c y comprobar si las curvas ξ(edad/τ_c) de las 7
  alturas colapsan.
- *Decisión que depende del resultado:* si b′ es compatible con 0, b > 0 **no puede
  reportarse** como evidencia de H1; el resultado pasa a ser «la pérdida de
  coherencia sigue a la duración de la fuente». Si b′ > 0 sobrevive con ≥ 3σ, H1
  conserva una señal y se justifica un control lineal (MD de baja amplitud o modelo
  armónico forzado con F(t)) y las réplicas.

**P2. ¿Qué mide ξ?**
- Validación con campos sintéticos (onda circular de λ conocida, onda + ruido, ruido
  puro) sobre la misma geometría de anillos y bins. Variantes con la media restada y
  con anillos de 5/10/15σ. Test de Bochner (A.2).
- *Decisión:* si ξ responde sobre todo a la fracción de energía de longitud de onda
  ≥ anillo, se sustituye por un observable espectral explícito (por ejemplo, el
  espectro espacial k de v_z en la capa, filtrado en el anillo) o se reformula como
  tal. Si responde a la coherencia de fase con ruido controlado, se mantiene con la
  media restada.

**P3. ¿Qué ventana y qué modo de onda son válidos?**
- Corregir `medir_eco_fondo.py` y volver a medir sobre los `.npz` existentes
  (`fig_eco_fondo.npz` ya guarda KE(z,t)). Pedir autorización para el cálculo
  estático de las constantes elásticas (c_L, c_T, c_R) y comparar con el frente de
  5.7–6.2σ/τ.
- *Decisión:* si el frente no es Rayleigh, se retira esa etiqueta del registro, se
  revisa qué componente (v_z frente a v_ρ) debe entrar en C, y se fija la ventana
  válida con velocidades medidas.

**Qué NO se recomienda por ahora:** nuevas velocidades, réplicas o losas más
grandes. Ninguna resuelve H-01 ni H-02, y P1 puede invalidar su motivación.

### 12.3 Distinguir A–E con la evidencia actual

| Afirmación | Evidencia existente | Prueba que la discrimina de las alternativas | Estado |
|---|---|---|---|
| A. La energía se propaga como un frente espacial | r_f ∝ t (p ≈ 1), c ≈ 5.7–6.2σ/τ | Ya discriminada frente a la difusión (r ∝ √t). Falta la sensibilidad al umbral | **CONFIRMADO** (frente de energía) |
| B. Correlaciones compatibles con un proceso colectivo | C_amp > 0 hasta varios σ durante el paso del pulso | Restar la media; campos sintéticos; comparar con la respuesta lineal | PROVISIONAL (trivialmente cierto para cualquier onda elástica de λ > anillo) |
| C. Onda elástica o acústica identificable | Ninguna en la losa profunda (ρ_a y 4.76 solo en la placa) | c_L, c_T, c_R calculados; tiempos de llegada P/S/R; polarización elíptica y decaimiento con la profundidad en la losa profunda; benchmark de Lamb con h10 | **NO DEMOSTRADO** |
| D. El movimiento colectivo pierde organización con el tiempo | ξ cae con la edad en anillos fijos | Separar la salida del pulso del anillo (cinemática) de la pérdida de fase en el lugar: normalizar por τ_c (P1), anillos más estrechos, media restada | PROVISIONAL; la explicación cinemática no está descartada |
| E. Redistribución compatible con la termalización | Ninguna para la superficie | Con la media local restada: equipartición entre componentes (v_ρ, v_φ, v_z), virial KE/PE local, curtosis de la distribución de velocidades → gaussiana, en anillos a edades tardías (dentro de ~9 τ) | **NO DEMOSTRADO** |

---

## 13. Comprobaciones realizadas y no realizadas

**Realizadas (todas de solo lectura sobre datos existentes; ningún archivo del
repositorio modificado):**
1. Estado de Git, ramas, remoto, diffs de los 4 archivos modificados, lista de los 10 sin seguimiento.
2. Lectura completa de `in.bounce_cluster`, `run_ondas_profunda.sh`,
   `run_noche_pipeline.sh`, `medir_coherencia_frente_estela.py`, `leer_dump.py`,
   `ajustar_tau_th_{7v,7v_int,7v_bloques,censurado}.py`, `cargar()` de
   `ajustar_tau_th_robusto.py`, `medir_eco_fondo.py`; docstrings de 9 scripts de
   observables; `00_pregunta_activa.md` completo; `pyproject.toml`, `README.md`,
   `INDEX.md`, `CLAUDE.md`.
3. **Re-ejecución de `ajustar_tau_th_7v.py --nboot 600`**: salida idéntica a `ajuste_tau_th_7v.log`.
4. Conservación de etotal + UF en las 7 corridas profundas (§6.2).
5. Duración del pulso de contacto frente a τ_th (§8.2).
6. Base local frente a cartesiana, resta de media y dmax en 4 frames de h28.15 (§7.1).
7. Cobertura de edades por anillo, velocidad e intersección del frente sin saturados (§7.2, §9).
8. Existencia del backend de setuptools; versiones de numpy, scipy y matplotlib; presencia de `lmp`.
9. Historia de los borrados de `python/` y `tests/`.

**No realizadas:**
- Ninguna simulación LAMMPS (tampoco el cálculo de las constantes elásticas).
- Re-ejecución de `ajustar_tau_th_7v_int.py`, `_bloques.py` y `medir_fusion_bola.py`
  (se cotejaron sus logs con la bitácora; coinciden).
- Re-ejecución de `medir_coherencia_frente_estela.py` sobre las trayectorias (~7 min
  por corrida): no hacía falta para la auditoría.
- Línea 1 (sweep N, N_c, manuscrito RBEF): no se re-verificaron las cifras; solo se
  aclaró la cuestión de definiciones de N_c.
- Test de Bochner, campos sintéticos, sensibilidad al umbral del 15 %.
- **Revisión bibliográfica.** No se hizo búsqueda nueva. Cualquier afirmación de
  novedad («la intersección … no aparece en la búsqueda», bitácora l. 623–625) queda
  **pendiente**. Hay atribuciones registradas como no verificadas: el año y volumen
  de Fu et al. (citado «PRE 2018»; posible PRE 100, 010101 (2019)) y lo que realmente
  mide Valentini & Dumitrică 2007 (PRB 75, 224106).

---

## 14. Datos que necesito del investigador

1. **Derivación de c_L = 8.28σ/τ** (constantes elásticas usadas, a qué temperatura y
   con qué cutoff/shift), o autorización para calcularlas con un input estático pequeño.
2. **Decisión sobre los 10 archivos sin confirmar**: ¿es definitiva la versión actual
   de `ajustar_tau_th_7v*.py`, `medir_fusion_bola.py` y la bitácora del 10-12? Sin
   ellos en git, el resultado vigente no es reproducible.
3. **Definición operativa de «calor»** acordada con Gonzalo: ¿desorden de fase
   espacial (ξ), equipartición entre componentes, distribución maxwelliana local, o
   pérdida de memoria temporal? Cada una exige un observable distinto.
4. **¿Hay alguna corrida de baja amplitud o armónica** que sirva de referencia lineal
   (por ejemplo, de `slab_test/` o de pruebas de humo)?
5. **Parámetros exactos de `ondas_N79_libre` y `ondas_N79_grande`** (h0, Nz, dump) si
   se quiere mantener alguna afirmación sobre ellas (ρ_a, 4.76σ/τ).
6. **Opciones de compilación de LAMMPS.** La versión ya está CONFIRMADA: las 7
   corridas profundas registran «LAMMPS (7 Feb 2024 - Update 1)». Falta saber si el
   binario `/usr/bin/lmp` es el paquete de la distribución o una compilación propia.
7. **El PDF de LeapSpace y las referencias** citadas en `estado_del_arte.html` con DOI,
   para cerrar la revisión bibliográfica.
