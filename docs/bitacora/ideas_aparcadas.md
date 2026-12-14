# Ideas aparcadas

> Desvíos: buena física que **no** es la pregunta activa. Aparcar no es
> descartar. Se revisan cuando la pregunta activa se cierre, no antes.

---

**2026-08-08 — Fronteras no reflejantes exactas (GLE / kernel de memoria / PML
atomístico).** Adelman & Doll (1976), Cai et al. (PRL 2000), E & Huang (PRL
2001), To & Li (PRB 2005), Karpov et al. (2005), MD-PMDL. Tentador porque es
*la* solución correcta al problema del eco y hay literatura madura. Es un
proyecto de métodos numéricos, no la pregunta de Gonzalo; la capa amortiguadora
graduada (Holian & Ravelo 1995) basta si se coloca bien y se verifica R<1%.

**2026-08-08 — SED / dispersión de fonones completa de la superficie.**
Thomas & McGaughey (PRB 81, 081411, 2010), análisis por modos normales.
Tentador porque daría la relación de dispersión medida y separaría ramas.
Responde "qué modos", no "sonido o calor". Además los dumps actuales están
aliaseados (ω_Nyquist=12.6 < ω_Debye≈33 τ⁻¹). Volver si χ(r,t) resulta ambiguo.

**2026-08-08 — Paquetes de onda monocromáticos (Schelling et al., APL 80, 2484,
2002) como física, no como test.** Tentador para medir la transmisión modo a
modo en la superficie. Como *test de la esponja* sí entra en el plan (paso P6);
como estudio de transporte de fonones, es otro proyecto.

**2026-08-08 — Modelo de dos temperaturas / spike térmico (línea
Averback-Ghaly, Duffy & Rutherford).** Tentador por el paralelo directo con
impacto de cúmulos. No hay electrones en LJ: el TTM no aplica. Lo que sí sirve
de esa línea es el protocolo de separación flujo/térmico, y eso ya está en el
plan.

**2026-08-08 — Explicar el exponente p=1.34 de la corrida esponja.** Ya no hay
nada que explicar: la corrida es inválida (esponja en unidades lattice). No
gastar tiempo en reconciliarlo con p≈1.0 de la corrida libre.

**2026-09-11 — Videos del corte transversal (modos `ke`, `vz`, `chi`).**
`scripts/render_corte_transversal.py` (commits 81c22d5 y e54c4c2, 10-ago) y los
mp4 en `data/outputs/activo/ondas_N79_profunda_h28.15/`. Tentador porque el
corte por el eje del impacto es, de verdad, la única vista donde se ven a la vez
la longitudinal bajando, la Rayleigh corriendo y la estela caliente — y el modo
χ por átomo separa visualmente onda de calor. Es **producto**, no medición: se
hizo el mismo día que salió el resultado ξ frente/estela y no tiene destinatario
ni fecha. Se retoma cuando haya reunión con Gonzalo agendada, y entonces con una
sola figura, no con seis renders.

**2026-09-11 — χ por átomo (media local de vecinos a 3 σ) como observable, no
como color.** El modo `--modo chi` del render calcula, por átomo,
u = velocidad media local y χ = |u|²/(|u|²+|v−u|²). Es una tercera definición de
coherencia, distinta de η (muerta) y de C_amp (viva). Tentador porque es local y
no necesita anillos. Aparcada por la misma razón que mató a χ global: no se ha
mostrado que tenga plateau frente al cutoff de vecinos (3 σ es una elección, no
una medida). Si C_amp sobrevive al ajuste de τ_th(v), no hace falta; si no
sobrevive, este es el siguiente candidato y lo primero que hay que hacerle es la
curva χ vs cutoff.
