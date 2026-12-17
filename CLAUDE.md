# CLAUDE.md – Distribución de energía en impactos de nanocúmulos LJ

Guía de referencia para el proyecto activo con Claude Code.

---

## Descripción del proyecto

Simulación de dinámica molecular (LAMMPS, unidades LJ) del impacto de un
nanocúmulo Lennard-Jones sobre una superficie FCC bajo gravedad constante.

**Pregunta central:**
> Dado un impacto con energía E₀, ¿cómo se distribuye entre los tres canales:
> CM de la bola / modos internos de la bola / fonones de la superficie?

**Canales de energía (3):**
- α_CM  = e₁² = h₁/h₀  (fracción CM vertical, = COR al cuadrado)
- α_TB  = T_B/E₀        (KE interna de la bola → "temperatura" de la bola)
- α_surf = ΔE_surf/E₀   (fonones superficie, medido directamente)
- α_ball = 1 − α_CM − α_surf = α_TB + α_VB  (energía interna total; α_VB = PE
  vibracional ≈ T_B por virial, su exceso sobre T_B es la parte anarmónica.
  Al calcularse por cierre, α_VB incluye la pequeña KE lateral del CM:
  mediana 5×10⁻⁴E₀, <0.02E₀ para N≥55). Con la losa 24×24×14, α_ΔVB y α_lat se
  miden directamente y el cierre independiente da |1 − Σα| ≤ 3×10⁻⁴ E₀
  (`scripts/tabla_articulo_S24.py`).

**LOSA DE REFERENCIA = 24×24×14 (desde 2026-12-14).** La losa 8×8×6 de los sweeps
antiguos subestima α_surf en 28–47 % (D-012, D-013). Todo valor de α_surf,
α_ball, f_ball o N_c^ef obtenido con 8×8×6 está sesgado; solo existe la 24×24×14
para N=79. A v=0.67 ni siquiera 16→24 converge (+0.024).

**Observable clave:** α_TB ≈ 0.20 en meseta (media sobre 20 orientaciones, medias 0.19–0.22,
P6 «MESETA», D-016), ya desde v = 0.67 (N=79, losa 24×24×14).

**ORIENTACIÓN (D-016, `resultados/superficie/orientaciones_S24.log`):** la orientación de la
bola cambia la partición tanto como v (sd 0.04–0.20 por canal, no ±0.03). La orientación
canónica (redes alineadas, S24_h*) es atípica: la más elástica, α_surf bajo la media. Medias:
α_surf 0.14→0.34, α_CM 0.51→0.16, f_ball 0.59–0.66, N_c^ef ≈ 79 ± 16 (no 25). r(α_TB, α_surf)
≈ −0.9; la orientación conserva su rango en todas las v. **Cara plana CONFIRMADA (D-017, prueba
declarada en 20 orientaciones nuevas):** n_c = átomos a < 1σ del punto más bajo, ρ(n_c, α_surf) =
0.83, p < 1e-4 → más α_surf, menos α_TB. El régimen I «casi elástico» es solo de la canónica.
Losas y estructura son SOLO de la canónica; contacto y Hunter tienen además O11, O20, O09; sweep
N tiene además O01–O10 (D-017, `resultados/superficie/D017.log`).
El canal potencial α_VB ≈ α_TB (virial de sólido casi armónico; el exceso
α_VB − α_TB crece con v y es la parte genuinamente anarmónica).

**REFORMULACIÓN tras arbitraje simulado (2026-07-03, ver docs/manuscritos/rbef/arbitraje/carta_respuesta_referi.md):**
La equipartición se aplica a la energía DISIPADA, no a E₀. Cantidad correcta:

```
f_ball = α_ball/(α_ball + α_surf) = (3N-3)/(3N-3 + 3·N_c^ef)
```

con N_c^ef ≈ 25 ± 8 «constante» ajustado con la losa 8×8×6. **Con la losa 24×24×14
(D-015) la constancia en N NO se confirma:** N_c^ef = 443 ± 297 (N=13), 35.5 ± 8.6 (55),
24.9 ± 1.7 (79), 23.1 ± 3.6 (87); β = −1.42 ± 0.32 con los 4 N («decrece»), −0.95 ± 0.62
sin N=13 («no determinado»). N=13 casi no se calienta (α_TB ≤ 0.06, f_ball ≤ 0.39: cúmulo
casi rígido). Meseta de α_TB solo para N=79 (0.22) y N=87 (0.25). La consecuencia
«f_ball → 1 para N grande» queda sin respaldo. **Con 10 orientaciones (D-017):** N_c^ef = 30 ± 3
(N=13), 85 ± 13 (55), 62 ± 18 (79), 32 ± 4 (87): NO monótono; β(4 N) = +0.18 ± 0.08 con χ²/ν =
16.5 (ninguna ley de potencia), β(sin 13) = −2.0 ± 0.4. El 443 de N=13 era de la canónica. Meseta
de α_TB también solo en N=79 y 87.
N_c medido en el dump (losa 8×8×6) da TRES escalas:
N_c^ef≈25 << N_c^geom≈45-90 << N_c^part≈300-410 (la superficie es un
reservorio ancho pero casi elástico). El viejo N_c≈290 coincidía por
accidente con N_c^part. Estructura de la bola con la losa 24×24×14 (D-015, criterio B.4):
sólida hasta v = 1.43; en v = 1.71 y 2.01 T_eff máx = 0.325 y 0.419 (> 0.30) → régimen III =
v ≳ 1.7. Pero los enlaces se recuperan tras el contacto (S medio 0.995 y 0.96; mínimo 0.74–0.76
durante el contacto): caliente, no fundida. El «≈30 % de enlaces rotos a v≈2» de B.4 antiguo
no se reproduce.

**Hunter (D-013, D-014, D-017):** con la fuerza de contacto muestreada cada paso, la
radiación de contacto puntual NO predice α_surf: con el espectro completo la
sobreestima (×10 a v=2 solo en la canónica; en O11/O20/O09 R_full = 0.46–1.18); en su banda
válida (ω ≤ c_L/a) la subestima ×1.0–2.0 según la orientación (R_low crece levemente con v en
las orientaciones típicas: la regla de D-017 da «NO SE REPITE»). El «R ≈ 1» de D-013 era un
efecto del muestreo cada 0.1 τ. **Contacto:** no hertziano SOLO en la canónica (F_max ∝ v^1.59);
en O11, O20 hertziano (s = 1.37, 1.23), en O09 s = 1.10.

Manuscrito activo: docs/manuscritos/investigacion/borrador_v4.tex (artículo de
investigación, español, formato PRE). El v3 de la RBEF queda como versión docente.

**Nota sobre N:** Los shells FCC completos centrados en un sitio de red son
N=13, 55, 79, 87, ... El shell completo N=79 (r < 2.45σ) es el cluster
canónico del paper. El valor "N=83" en datos anteriores era un artefacto del
método `create_atoms region sphere` con el centro fuera de un sitio de red.

---

## Rama y remote

**Rama principal:** `main` (PR #1 de `reorg/estructura-investigacion` integrado el 2026-12-14).
**Remote:** `https://github.com/fwasaff/inelastic-rebound-md`

```bash
git checkout main
git fetch origin && git status
```

La cuenta activa de `gh` puede no ser `fwasaff` (dueña del repo). Para push/PR sin
cambiarla: `GH_TOKEN="$(gh auth token --user fwasaff)" git -c credential.helper= -c
'credential.helper=!gh auth git-credential' push`.

---

## Estructura del repositorio

Mapa completo y cómo navegarlo: `docs/README.md`. Equivalencias de rutas
antiguas: `docs/MAPA_RUTAS.md`.

```
inelastic-rebound-md/
├── CLAUDE.md, README.md
├── lammps/                 ← inputs (in.bounce_cluster, in.bounce_reprod, in.minimize_cluster)
│   └── clusters/           ← bolas pre-minimizadas N=1,2,7,13,55,79 (N=79 canónico)
├── scripts/                ← 76 scripts planos; clasificados en scripts/INDEX.md
├── data/outputs/           ← corridas y salidas (70 GB, NO versionado): activo/ terminado/ retirado/
├── resultados/             ← registro de resultados (README.md) + figuras de la línea superficie
└── docs/
    ├── bitacora/           ← 00_pregunta_activa.md (UNA pregunta), sesiones/, ideas_aparcadas.md
    ├── protocolo/          ← declaraciones previas, decisions.md, evidence_matrix.md, roadmap.md
    ├── auditoria/          ← auditoría 2026-10-15 + matriz de resultados
    ├── literatura/         ← estado del arte
    ├── manuscritos/
    │   ├── investigacion/  ← borrador_v4.tex (ACTIVO, artículo de investigación)
    │   ├── rbef/           ← borrador_rbef_v3.tex (versión docente), figuras/, arbitraje/
    │   ├── notas_teoricas/ ← einstein_approach, equiparticion_y_virial, onda_vs_calor_fonones
    │   └── comparacion_2012/
    └── reuniones/gonzalo/  ← presentaciones, guiones, videos
```

---

## Estado actual — valores de referencia (N=79, losa 24×24×14)

ORIENTACIÓN CANÓNICA (atípica, ver D-016; el borrador usa las medias sobre orientaciones).
Fuente: `resultados/superficie/tabla_articulo_S24.log` (corridas
`data/outputs/activo/recalculo_superficie/S24_h*`, c_ps=0, dt=0.005, T_ball=0, una
trayectoria por altura; sin dumps). Incertidumbre de una trayectoria: ±0.03 en α_CM,
α_TB, α_ΔVB; ±0.004 en α_surf (D-012).

| h₀ (LAMMPS) | v (σ/τ) | e₁    | α_CM  | α_TB  | α_ΔVB | α_surf | α_ball | f_ball | N_c^ef |
|-------------|---------|-------|-------|-------|-------|--------|--------|--------|--------|
| 11.03       | 0.669   | 0.910 | 0.828 | 0.017 | 0.052 | 0.103  | 0.069  | 0.40   | 117    |
| 18.64       | 0.922   | 0.722 | 0.521 | 0.192 | 0.160 | 0.127  | 0.352  | 0.74   | 28     |
| 28.15       | 1.157   | 0.625 | 0.391 | 0.222 | 0.262 | 0.125  | 0.484  | 0.79   | 20     |
| 41.47       | 1.427   | 0.643 | 0.413 | 0.223 | 0.220 | 0.144  | 0.443  | 0.75   | 25     |
| 58.6        | 1.711   | 0.593 | 0.352 | 0.231 | 0.255 | 0.163  | 0.486  | 0.75   | 26     |
| 79.53       | 2.006   | 0.558 | 0.311 | 0.198 | 0.274 | 0.217  | 0.472  | 0.69   | 36     |

Contacto (fuerza fina, D-014, `resultados/superficie/fuerza_fina.log`; solo canónica, ver D-017):
F_max = 39.5 → 207.6 ε/σ, ∝ v^(1.59 ± 0.13); intervalo con Uc > 0: 7.8 → 5.1 τ. Regímenes: casi
elástico (v ≲ 0.7), calentamiento interno en meseta (0.9–1.4), bola caliente (v ≳ 1.7,
T_eff > 0.30 pero enlaces recuperados; D-015).

Sweep N con la losa 24×24×14 (D-015): `resultados/superficie/sweepN_S24.log`
(`scripts/analizar_sweepN_S24.py`; corridas `data/outputs/activo/sweepN_S24/N{13,55,87}_h*`
y dumps de la bola `D79_h*`).

### HISTÓRICO (losa 8×8×6, α_surf sesgado): Sweep N ∈ {13, 55, 79, 87} × 6 alturas (c_ps=0)

| N   | α_TB meseta (v>1.1) | Nc_eff | Predicción Nc=290 | Estado meseta      |
|-----|----------------------|--------|-------------------|---------------------|
| 13  | 0.066 (sin meseta)   | ~169   | 0.040             | ✗ aún creciendo     |
| 55  | 0.217                | ~195   | 0.157             | ✓ aprox. constante  |
| 79  | 0.244                | ~241   | 0.212             | ✓ constante         |
| 87  | 0.250                | ~258   | 0.229             | ✓ constante         |

**Hallazgos del sweep:**
1. α_TB aumenta monótonamente con N ✓ (confirma la tendencia)
2. N=13 NO alcanza la meseta en v ≤ 2.0σ/τ — el cluster es demasiado rígido
3. Nc_eff crece con N (no constante): sugiere Nc ∝ área de contacto ∝ N^(2/3)
4. La fórmula captura la tendencia pero subestima α_TB por ~10–25%

**Figura generada:** `data/outputs/terminado/fig_alpha_TB_vs_N.pdf`
(Los Nc_eff de esta tabla son de la fórmula antigua con E₀, no la de f_ball.)

---

## Hoja de ruta — próximos pasos

### Corridas pendientes para el borrador v4 (requieren autorización, D-004)
1. ~~Sweep N ∈ {13, 55, 87} × 6 alturas con losa 24×24×14~~ HECHO (D-015).
2. ~~Conjunto de orientaciones de la bola (20 × 6 alturas, N=79, 24×24×14)~~ HECHO (D-016).
2b. ~~Cara plana, fuerza fina en 3 orientaciones, sweep N con 10 orientaciones~~ HECHO (D-017).
3. Losa mayor que 24×24×14 a v=0.67 (convergencia en tamaño a v baja).
4. ~~N=79 × 6 alturas con dumps de la bola~~ HECHO (D-015).
5. Fuerza resuelta por átomo de superficie (hipótesis del contacto extendido, D-014).

### Línea B — onda o calor en la superficie (pedido de Gonzalo; losas profundas 80×80×40)
Borrador: `docs/manuscritos/superficie/borrador_superficie_v1.tex`. K1 (D-018, k–ω): la
Rayleigh existe y va a la velocidad de la red (la cresta lenta en [100] es dispersión de red).
K2 (D-019, energía por modo): NO CONCLUYENTE por la regla; la alta frecuencia la fija el
contacto (f_hi 0.0001 → 0.10 con v) y no se redistribuye en ~15 τ (h10 deriva igual: suelo
lineal). Videos: `docs/reuniones/gonzalo/videos_reunion/03_lineaB_onda_calor_2026-12/`.
F1 (D-020, MD nueva: modo de Rayleigh plano sin bola en losa periódica 24×24×40, 500 τ):
con amplitudes de impacto real (ε ≤ 0.027, medidas en los dumps) la onda NO pierde nada a modos
incoherentes en 500 τ (f_inc = semilla 1e-4); a ε = 0.060 se vuelve inestable (umbral entre 0.027
y 0.060; f_inc 0.28 en [100], 0.033 en [110]). R3: IRRELEVANTE EN EL REBOTE (τ_imp > 7e3 τ).
C1 (caja 36) no converge cerca del umbral. Lectura: el calor del sustrato lo deja el contacto; la
onda no termaliza en la escala del rebote. Plan: `docs/protocolo/2026-12-16_plan_lineaB_MD_nueva.md`.
Siguiente: decidir con Gonzalo (cerrar la línea o F1b: T > 0 puede bajar el umbral; MD nueva).

### (Histórico) Extender sweep a N más pequeños — N ∈ {1, 2, 7}, losa 8×8×6

### Paso B — Observar h* (simulación larga)
Correr h₀=28σ, N=79, 5000τ para verificar convergencia a la meseta
h* = T_B/(Mg) predicho por Gutiérrez 2012.

### Paso C — Adhesión c_ps=1
Repetir sweep con LJ completo (bola-superficie atractiva).
Medir umbral h₀*(N) donde la bola no rebota (KE < energía de adhesión).

---

## Script LAMMPS principal: `in.bounce_reprod`

**Variables configurables vía `-var`:**

| Variable  | Defecto | Descripción |
|-----------|---------|-------------|
| h0        | 11.03   | Altura inicial del CM [sigma] |
| g         | 0.026   | Gravedad [sigma/tau²] |
| a0        | 1.5496  | Parámetro de red FCC argón LJ |
| Nx,Ny,Nz | 8,8,6   | Celdas de la superficie |
| rball     | 2.64    | Radio de la bola [sigma] |
| dt        | 0.005   | Paso de tiempo [tau] |
| t_total   | 400.0   | Tiempo de simulación [tau] |

**Nota crítica sobre `lattice fcc`:** En `units lj`, el parámetro de
`lattice fcc scale` es la densidad reducida ρ* = N/V, NO el parámetro de
red. Para a₀ = 1.5496σ se usa `$(4/(a0³)) ≈ 1.0742`.

**Observables en `bounce.dat`:**
```
time  Zcm  Vcmz  KB  TB  VB  Uc  UF  KB3d
```
- KB  = KE traslacional z del CM de la bola
- TB  = KE interna de la bola (= c_ball_ke - KB3d)
- VB  = PE intra-bola (= c_pe_ball - 0.5·c_Uc)
- Uc  = PE colisional bola-superficie (compute group/group)
- UF  = PE gravitatoria = M·g·Zcm
- KB3d= KE traslacional 3D del CM

---

## Cómo correr

### Reproducción Gutiérrez 2012 (N=83, c_ps=0)

```bash
# Generar tabla de potencial repulsivo
python3 scripts/gen_tabla_repulsiva.py \
    --output data/outputs/terminado/reprod_2012/table_repulsiva.txt

# Correr las 6 alturas
bash scripts/run_reprod.sh --jobs 4

# Analizar
python3 scripts/analizar_reprod.py --outdir data/outputs/terminado/reprod_2012
python3 scripts/analizar_reprod_fisica.py
```

### Una simulación individual

```bash
cd data/outputs/mi_run
cp ../../reprod_2012/table_repulsiva.txt .
lmp -in ../../../lammps/in.bounce_reprod \
    -var h0 28.15 -log lammps.log -screen none
```

---

## Hardware y tiempos de referencia

**CPU:** benchmark LAMMPS 7 Feb 2024 → ~1.37 M atom-steps/s

| Simulación          | Átomos | Pasos     | Tiempo estimado |
|---------------------|--------|-----------|-----------------|
| Un rebote (400τ)    | ~1620  | 80 000    | ~1.5 min        |
| 6 alturas en serie  | ~1620  | 480 000   | ~9 min          |
| Largo (5000τ)       | ~1620  | 1 000 000 | ~12 min         |
| Un rebote, losa 24×24×14 (400τ) | ~32 300 | 80 000 | ~36 min (1 hilo); ~45 min c/u con 6 en paralelo |

---

## Resultados de la reproducción (N=83, c_ps=0)

### Partición de energía en el primer rebote

### Reproducción 2012 (in.bounce_reprod, N variable ~79–84, c_ps=0) — HISTÓRICO, losa 8×8×6

| h₀_eff (σ) | v_imp (σ/τ) | e₁    | α_CM  | α_TB  | α_VB  | α_surf | α_ball |
|------------|-------------|-------|-------|-------|-------|--------|--------|
| 8.53       | 0.666       | 0.906 | 0.822 | 0.071 | 0.039 | 0.068  | 0.110  |
| 16.21      | 0.918       | 0.697 | 0.486 | 0.221 | 0.234 | 0.059  | 0.455  |
| 25.77      | 1.158       | 0.662 | 0.438 | 0.187 | 0.274 | 0.101  | 0.461  |
| 38.94      | 1.423       | 0.660 | 0.435 | 0.234 | 0.196 | 0.135  | 0.430  |
| 56.41      | 1.713       | 0.618 | 0.382 | 0.231 | 0.284 | 0.104  | 0.514  |
| 77.24      | 2.004       | 0.503 | 0.253 | 0.244 | 0.342 | 0.160  | 0.586  |

**Hallazgo:** α_TB ≈ 0.22 constante para v > 0.9 σ/τ.
α_ball = α_TB + α_VB ≈ 0.43–0.59 (total interno cinético + potencial).
α_surf ≈ 0.06–0.16 (mucho más pequeño que α_ball).

### N=79 fijo (in.bounce_cluster, cluster_N79_min.dat, c_ps=0) — HISTÓRICO, losa 8×8×6 (ver tabla de referencia arriba)

| h₀_eff (σ) | v_imp (σ/τ) | e₁    | α_CM  | α_TB  | α_VB  | α_surf | α_ball |
|------------|-------------|-------|-------|-------|-------|--------|--------|
| 8.81       | 0.677       | 0.924 | 0.853 | 0.021 | 0.056 | 0.070  | 0.077  |
| 17.21      | 0.946       | 0.708 | 0.502 | 0.213 | 0.208 | 0.077  | 0.421  |
| 25.91      | 1.161       | 0.552 | 0.304 | 0.319 | 0.310 | 0.066  | 0.629  |
| 41.80      | 1.474       | 0.633 | 0.401 | 0.257 | 0.264 | 0.078  | 0.521  |
| 56.93      | 1.721       | 0.614 | 0.378 | 0.197 | 0.328 | 0.098  | 0.525  |
| 79.03      | 2.027       | 0.587 | 0.345 | 0.204 | 0.294 | 0.156  | 0.499  |

α_TB ≈ 0.21–0.26 para v > 0.9. (La «predicción α_TB(79) = 0.212 con Nc≈290» quedó
superada por la reformulación con f_ball.)

### Nivel de contacto efectivo
z₀ ≈ 11.6–11.8 σ en la losa 8×8×6 (media de los mínimos de Zcm; en cada losa se
recalcula igual). Todas las alturas h_n
se miden relativas a z₀. El parámetro LAMMPS h0 se mide desde z_box_top
(= Nz·a₀ ≈ 9.30σ); la diferencia es z₀ - z_box_top ≈ 2.3σ.

---

## Física de los scripts LAMMPS

### Potenciales
- Superficie-superficie: LJ completo, rc=2.5σ
- Bola-bola: LJ completo, rc=2.5σ
- Bola-superficie: puramente repulsivo (c=0), tabla pre-generada
  - Para c_ps=1 (Paso 5): `pair_coeff 1 2 lj/cut 1.0 1.0 2.5`
- **`pair_modify shift yes` es obligatorio** para el balance energético:
  sin shift, cada par que cruza rc salta ±0.0163ε en la PE registrada y el
  cierre Σα=1 falla por 2–6% de E₀ por impacto (la 5ª capa de vecinos FCC
  está en 2.45σ). El shift no cambia fuerzas ni trayectorias: los α por
  método residuo de runs antiguos siguen siendo válidos.

### Dinámica
- NVE global, sin termostato (reproduce Gutiérrez 2012)
- Capas inferiores fijas: `fix setforce 0 0 0` (2 capas del fondo)
- Gravedad solo en la bola: `fix gravity vector 0 0 -1`
- Pared reflectante en zlo: `fix wall/reflect` solo en `mobile_surf`

---

## Convenciones

- Unidades LJ: longitud en σ, energía en ε, tiempo en τ, masa en m
- Argón: ε ≈ 0.0104 eV, σ ≈ 3.4 Å, τ ≈ 2.15 ps, m = 39.95 uma
- Scripts de análisis: Python simple (numpy + matplotlib + scipy)
- No usar framework OOP; un script por tarea
- Terminología (acordada 2026-11-27, sin anglicismo «plateau»):
  - **converge / convergencia en tamaño, dt, celda** = el valor deja de cambiar al refinar un
    parámetro numérico (comprobación de artefacto).
  - **meseta / no depende de v** = una cantidad física deja de variar con la velocidad de
    impacto (p. ej. α_TB para v > 0.9).
