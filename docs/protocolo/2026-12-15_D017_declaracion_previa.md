# Declaración previa — D-017: planitud del contacto, fuerza fina en orientaciones típicas y sweep N con orientaciones (losa 24×24×14)

**Escrita:** 2026-12-15, ~10:15, ANTES de lanzar y antes de escribir el análisis.
**Autorización (D-004):** Felipe, 2026-12-15 ~10:00: «Sigamos con las corridas que nos faltan»,
en respuesta a la propuesta (1) orientaciones típicas para fuerza fina/Hunter y N_c^ef(N),
(2) prueba declarada de la hipótesis de la cara plana.
**Motivo:** D-016 mostró que la orientación canónica (redes alineadas) es atípica y que la
orientación cambia la partición tanto como v. Todo lo de contacto, Hunter y tamaño N está
medido solo con la canónica. La relación cara plana → α_surf es exploratoria (ρ = 0.85, D-016).

Común a todo: `lammps/in.bounce_cluster`, losa (24,24,14), c_ps = 0, dt = 0.005, T_ball = 0,
t_total = 400; rotación `-var ax ay az` (extrínseca x→y→z). Partición con la convención de
`scripts/tabla_articulo_S24.py` (vía `scripts/figuras_v4/comun.py::particion`). Lanzador único
`scripts/run_D017.sh` (6 en paralelo, orden A → B → C). Salida `data/outputs/activo/D017/`.
Prueba previa (t_total = 1): N = 13 rotado arranca; fuerza fina con bola rotada (O11) reproduce
el inicio de `O11_h11.03`.

---

## Bloque A — prueba de la hipótesis de la cara plana (20 corridas)

**Corridas:** 20 orientaciones NUEVAS, `lammps/clusters/orientaciones_D017.txt`
(scipy `Rotation.random(20, random_state=20261215)`; sha256 `e8d96f34174b…`), N = 79,
una altura h0 = 41.47 (v ≈ 1.43; en D-016 el rango de α_surf de cada orientación se conserva en
todas las alturas, Spearman 0.96–1.00). Casos `A{kk}_h41.47`.

**Predictor (fijado ahora, `scripts/planitud_contacto.py`, sha256 `cb8f6b874d1a…`):**
n_c(1.0σ) = átomos de la bola rotada a menos de 1.0σ de su átomo más bajo. Valores ya
calculados para las 20 (k: n_c(1.0), n_c(0.6)):
01:14,6 02:11,6 03:9,5 04:14,7 05:16,8 06:17,9 07:10,4 08:9,5 09:12,6 10:9,5
11:15,8 12:16,8 13:11,7 14:9,4 15:9,4 16:10,7 17:9,5 18:15,7 19:10,4 20:10,5

**Controles:** C8 (|cierre| < 1e-3) y C9 (primer apogeo) como D-016; excluir e informar.

**P9 (principal):** Spearman ρ entre n_c(1.0σ) y α_surf en las corridas válidas, p unilateral
(permutación, 10⁵, semilla 17). «CONFIRMADA» si ρ ≥ 0.5 y p < 0.01; «REFUTADA» si ρ ≤ 0;
si no, «NO CONCLUYENTE».
**Secundarios (se informan, no cambian P9):** lo mismo con n_c(0.6σ); Spearman de n_c(1.0σ) con
α_TB (esperado negativo) y con α_CM (esperado positivo); ρ de P9 al juntar las 20 de D-016 en
h0 = 41.47 (40 corridas).

---

## Bloque B — fuerza fina y Hunter en tres orientaciones de D-016 (18 corridas)

**Orientaciones (regla fijada ahora):** las de ⟨α_surf⟩ (media sobre las 6 alturas de D-016)
mínima, más cercana a la mediana y máxima: **O11** (0.119), **O20** (0.245), **O09** (0.400).
× 6 alturas, con `-var ffine_t0/ffine_t1` en las mismas ventanas de D-014 ([20,34], [30,45],
[40,54], [50,63], [61,74], [73,85] τ). Casos `B{kk}_h{h0}`.

**Controles:**
- C5' reproducibilidad: α_surf frente a la corrida `O{kk}_h{h0}` de D-016: |Δ| < 0.005.
- C10 ventana: el intervalo con Uc > 0 cae dentro de la ventana fina; si no, se excluye esa altura.
- C4 (muestreo 1 vs 2 pasos < 2 %) y C2' (FFT vs Parseval < 1 %) como D-014.

**Análisis (por orientación, el de `scripts/analizar_fuerza_fina.py`, sin cambiar estimadores):**
- **P10 (contacto):** ajuste log F_max = a + s log v (6 alturas, no ponderado). «NO HERTZIANO»
  si s − 1.2 > 2·se; «HERTZIANO» si |s − 1.2| < 2·se; si no, «NO DETERMINADO». Se compara con la
  canónica (s = 1.59 ± 0.13).
- **P11 (Hunter):** R_full y R_low por altura; regla P1' de D-014 (veredicto por estimador;
  si difieren, «DEPENDE DE LA BANDA»). Pregunta: ¿se repite en las tres orientaciones el
  resultado de la canónica (R_full decrece con v; R_low 1.25–2.0 sin tendencia)? Se responde
  orientación por orientación; «SE REPITE» solo si las tres dan los mismos veredictos que D-014.
- Descriptivo: rango de R_low en cada orientación.

---

## Bloque C — sweep N con orientaciones (120 corridas)

**Corridas:** N ∈ {13, 55, 87} (`cluster_N{N}_min.dat`) × orientaciones O01–O10 de
`orientaciones_D016.txt` × 4 alturas (18.64, 28.15, 41.47, 58.6; las del promedio de N_c^ef en
D-015). Casos `C{N}_O{kk}_h{h0}`. Para N = 79 se usan las corridas O01–O10 de D-016 en esas
alturas (mismo diseño).
**Si no terminan todas:** se analizan las orientaciones completas en las 4 alturas para los tres
N (mínimo 6, el mismo conjunto para los 4 N) y se dice cuántas.

**Controles:** C8 y C9 por corrida.

**P12 (principal, N_c^ef(N) con orientaciones):** para cada N, ⟨f_ball⟩ = media de f_ball sobre
las 4 alturas × orientaciones, con SEM entre orientaciones (primero se promedia cada
orientación sobre las 4 alturas). N_c^ef(N) = (3N−3)(1−⟨f⟩)/(3⟨f⟩), error por propagación.
Ajuste ponderado log N_c^ef = a + β log N, en dos versiones como D-015: con los 4 N (principal)
y sin N = 13 (secundario). «CONSTANTE» si |β| < 2·se y |β|·log(87/13) < log 2 (no cambia más de
×2 en el rango); «CRECE»/«DECRECE» si |β| > 2·se; si no, «NO DETERMINADO». Si las dos versiones
difieren se informan ambas (como D-015).
**Secundarios:** ⟨N_c^ef⟩ como media directa por corrida (comparable con D-015); veredicto de
meseta de α_TB por N con la regla P6 de D-016 (|b|·0.79 < 0.03 y |b| < 2·se, 4 alturas).

---

## Qué cambia en el manuscrito
- P9 decide si la frase de la cara plana pasa de «exploratoria» a resultado, o se retira.
- P10/P11 deciden si las Secs. de contacto y Hunter valen más allá de la orientación de
  referencia o se acotan a ella.
- P12 reemplaza los N_c^ef(N) de la orientación de referencia en la sección de tamaño.

## Duración estimada
158 corridas, 6 en paralelo, ~45 min c/u → ~20 h (A ~2.5 h, B ~2.5 h, C ~15 h). Fin ~06:30 del
2026-12-16.
