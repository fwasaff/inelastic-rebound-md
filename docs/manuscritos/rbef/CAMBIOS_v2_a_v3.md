# Cambios de `borrador_rbef_v2.tex` a `borrador_rbef_v3.tex`

Respuesta a la ronda 3 de arbitraje simulado y a la verificación numérica del 2026-10-28.
Cada cambio se comprobó contra los datos (210 corridas en `data/outputs/terminado/cluster_orient/`,
tabla por corrida en `resultados/energia_canales/tabla_por_corrida.csv`).

## Números corregidos (el texto citaba una orientación, no el promedio de la Tabla I)
| Dónde | Antes | Ahora |
|---|---|---|
| Resumen ES/EN | α_surf ≈ 0.07–0.16 | 0.08–0.27 |
| Resumen, Sec. 4 | α_TB ≈ 0.22 constante; plateau 0.21–0.24 | ≈ 0.2 (0.22, 0.21, 0.19, 0.18; no exactamente constante) |
| Sec. 4 «Primero» | v = 0.68, «85 %» | v = 0.70, 76 ± 8 % |
| Sec. 4 | α_ΔVB 0.21–0.33; α_bola 0.4–0.6 | 0.21–0.31; 0.4–0.5 |
| Sec. 2 | KE lateral < 0.02 E₀, 0.06 «a baja v» | máx. ≈ 0.02 E₀ (N ≥ 55); ~0.06 en N = 2, 13 |
| Sec. 3b | \|ΔE\| < 0.03 ε; cierre directo < 10⁻⁴ | \|ΔE\| ≲ 0.06 ε; cierre 4×10⁻⁵ a 1.3×10⁻³ E₀ según orientación |

## Tabla II y N_c
- **Ventana de v:** la tabla incluía v = 2.0 (bola fundida) aunque el texto decía 1.1<v≲1.7. Ahora se calcula con 1.1<v<1.8 (`analizar_orient.py` lleva ahora `V_PLATEAU_MAX = 1.8`). N_c^ef pasa de 25.4 ± 8.1 a **24.2 ± 7.7**.
- **N_c^ef es ajustado, no medido.** Se dice. Se explica qué es el ±8 (dispersión entre corridas), que con el error estándar χ² ≈ 50, que el valor deriva con v (N = 79: 29→42; N = 87: 16→39) y que N_c = A·N^{2/3} ajusta igual (χ² 4.3 frente a 3.6). Lo robusto: N_c = N queda descartado (χ² 15.7) y f_ball → 1 para cualquier N_c sublineal.
- **N_c^part:** el texto decía «compresión máxima»; el valor publicado es un promedio en ventana (KE > 5 % del pico). Se corrige la definición y se da el valor en compresión máxima (87, 117, 372, 362, 381).
- **N = 13 «fuera de la tendencia»:** falso. N = 13 cae sobre la curva (+0.2σ); el punto que más se aparta es N = 7 (+1.5σ).
- **Equipartición:** se aclara que no hay equilibrio térmico bola–superficie (T ≈ 0.16 frente a ≈ 0.01) y que la ec. (8) es un modelo de un parámetro.
- Pie de la Tabla II: `f_ball` es la media de cocientes por corrida.

## Tamaño de losa (Sec. 3d)
Antes: «sesgo de ≈ 0.06 E₀» afirmado. Ahora: un solo test (una orientación, v = 1.43), con cambio de trayectoria incluido (α_cm también cambia), dentro de la dispersión entre orientaciones (σ = 0.09); queda como incertidumbre abierta con una sensibilidad gruesa. **Pendiente de cómputo:** repetirlo con las 5 orientaciones.

## Rebotes sucesivos (Sec. 6)
- h₁/h* = 0.96 es una coincidencia de la orientación o0 (α_cm = 0.30, α_TB = 0.32). Con 5 orientaciones: α_cm/α_TB = 1.8 (rango 0.6–4.6).
- La serie h_n no «decae geométricamente»: 7.9, 2.8, 1.2 σ y luego fluctúa entre 0.6 y 2.1 σ; h*_n sube de 8.3 a 10.8 y baja a 5.7. Se reescribe sin «atrapada».
- La lección de la conclusión pasa de «escala útil frente a atractor» a «una coincidencia de una orientación no es una ley».

## Fusión (Sec. 5)
T_ef = 0.003 → 0.28 era de una orientación; promedio: 0.02 → 0.25. La g(r) es de una sola orientación y se midió a v = 1.47 y 2.03 (no a 1.7). Se agrega la frontera 1.7–2.0 de las mediciones de supervivencia de enlaces. El plateau se acota a v < 1.8.

## Otros
- Comparación con 2012: se agrega el punto intermedio desfavorable (h₀^ef ≈ 17–18 σ: 0.43 en 2012 frente a 0.70 ± 0.14) y que no se explica.
- U_c: el texto decía que domina; en la compresión máxima es 13 % frente a 54 % de ΔV_B. Reescrito.
- Frases de «borrador anterior» eliminadas (N_c ≈ 290, límite 1/2 «que reportábamos antes», «hipótesis previa»); el límite 1/2 se presenta como lo que resulta de N_c = N. La leyenda de la Fig. 2 también.
- Resumen: «suman exactamente E₀» → «dan cuenta de E₀ (el cierre se verifica en las 210 corridas)»; «The result is surprising» eliminado.
- Actividades: «fructíferas» → «proponemos (no evaluadas en aula)»; Act. 2 pide editar `pair_modify`; Act. 3 indica `gen_cluster_init.py` + `in.minimize_cluster` y promediar orientaciones; Act. 4 reescrita (e₁^ef no estaba definido y la serie geométrica es falsa); Act. 5 pasa de afirmar a comprobar (el impulso de la gravedad durante el contacto es ~20 % de v a v ≈ 0.6).
- Bibliografía: Gutiérrez 2012 con título y DOI; Awasthi con F. Natali y título; Haberland 1994 es impacto energético (no *soft landing*); se agregan Saitoh et al. (PRL 105, 238001) y Kuninaka y Hayakawa (PRL 93, 154301). Verificadas por búsqueda.
- Fecha fija; `.gitignore` ahora versiona `docs/manuscritos/rbef/figuras/*.pdf` para que un clon compile.

## Pendiente — requiere a los autores
1. **ORCID de G. Gutiérrez** (comentario TODO en la cabecera).
2. **Público y prerrequisitos** (párrafo propuesto al final de la introducción) y **citas a la RBEF**: ninguna hasta ahora.
3. **Cita para T\* de fusión** de cúmulos LJ (0.30–0.35) y **definición del «contraste pico/valle»** de la g(r).
4. **Confirmar con Gonzalo** que el resultado de 2012 sobre la energía de contacto se atribuye correctamente (Sec. 1 y 4).
5. **Repetir el test de losa con 5 orientaciones** (cómputo).
6. **Repositorio público:** `origin/main` publica `docs/arbitraje/`, `.claude/agents/` y un `CLAUDE.md` con tablas obsoletas; hace falta limpiar `main` y congelar una versión (tag o DOI) antes de dar la URL. El README también tiene pasos que no funcionan de punta a punta (`medir_Nc.py` sin argumentos, falta `analizar_orient.py`).
7. Revisar la afirmación «unos 1–2 minutos por simulación» tras el cambio de tamaño de `in.bounce_cluster`.
