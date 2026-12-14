# Cómo se escriben los artículos de MD sobre impacto de nanocúmulos — y qué implica para el nuestro

**Fecha:** 2026-12-14. **Base:** los 12 artículos de investigación leídos el mismo día
(fichas en `docs/literatura/lecturas_frontera_sonido_calor.md`): Awasthi 2006 (PRL) y 2007 (PRB),
Saitoh 2009 (PTP) y 2010 (PRL y grafeno), Kuninaka 2009 y 2012 (PRE), Nietiadi 2022 (Sci. Rep.),
Jung 2010 (J. Aerosol Sci.), Chen 2009 (J. Nanopart. Res.), Valentini 2007 (PRB) y 2008, más los
de medio continuo (Hunter 1957, Wu 2005, Farin 2016).

---

## 1. Qué buscan (la pregunta)

Casi todos plantean la misma pregunta de fondo, con distintas variantes:
**¿Siguen valiendo los conceptos macroscópicos del choque (Hertz, JKR, restitución
viscoelástica, plasticidad) a escala de cientos o miles de átomos? ¿Dónde fallan y por qué?**

- Saitoh 2010 (PRL): «los conceptos macroscópicos de elasticidad, viscosidad y tensión
  superficial siguen valiendo para nanopartículas de unos cientos de átomos».
- Valentini 2007: «¿hasta dónde es relevante el venerable modelo de Hertz a escala nano?»
  (vale bajo 500 m/s; arriba manda un cambio de fase, no la plasticidad).
- Nietiadi 2022, Takato 2015, Awasthi 2007: comparan con JKR y números adimensionales.
- Jung 2010: si los modelos de plasticidad (Rogers–Reed) sirven para nanopartículas.

**El resultado típico tiene la forma «la teoría X vale en el régimen A; en el régimen B aparece
el mecanismo Y, propio de la escala nano».**

## 2. Qué miden

| Observable | Quién | Cómo |
|---|---|---|
| Coeficiente de restitución e(v), normal y tangencial | todos | velocidad del CM antes y después |
| Probabilidad de adhesión / rebote | Awasthi, Jung, Nietiadi | fracción de 50–100 orientaciones |
| **Reparto de la energía por canales** | **Jung, Chen**, Valentini | cinética de traslación, rotación, energía potencial y térmica de la partícula; KE y PE del sustrato (Chen) |
| Energía por **fases** del choque | Jung (carga/descarga), Chen (deformación/recuperación/rebote) | curvas de energía vs. t |
| Radio de contacto, penetración y fuerza | Valentini, Nietiadi | contra Hertz/JKR (a ∝ v^{2/5}) |
| Estructura (coordinación, g(r), fases) | Valentini, Jung, Nietiadi | para identificar fusión, β-Sn, dislocaciones |
| Temperatura de la partícula T_p(t) y mapas T(x) | Valentini, Saitoh-grafeno | T cinética local |

**El sustrato** casi siempre es rígido (Jung, Saitoh 2009, Kuninaka) o un baño de Langevin
(Awasthi, Valentini). **Solo Chen mide la energía del sustrato**, y no la separa en onda y
calor.

## 3. Cómo analizan

1. **Todo en función de la velocidad de impacto**, con regímenes separados por umbrales
   (Jung: v < 0.15 elástico, 0.15–0.57 transición, > 0.57 plástico con transición sólido–sólido).
2. **Números adimensionales** para colapsar datos: Weber We = E_cin/E_adh (Awasthi, Jung),
   v/c, v/v_fluencia (Wu).
3. **Comparación cuantitativa con una teoría de medio continuo, sin parámetros ajustables
   o con pocos**: Hertz (a ∝ v^{2/5}, τ_c ∝ v^{−1/5}), JKR, Brilliantov (restitución
   viscoelástica), Hunter (energía radiada ∝ v^{3/5}).
4. **Estadística sobre orientaciones o condiciones iniciales**: 50–100 por punto (Awasthi),
   100–5000 (Kuninaka), con barras de error = desviación estándar o distribuciones completas
   de e.
5. **Diagnóstico estructural para nombrar el mecanismo** (coordinación, g(r)) cuando la teoría
   falla.
6. **Tabla de conversión a unidades reales** (argón, cobre) en métodos (Jung, Valentini en m/s).

## 4. Cómo lo escriben

- **Estructura:** Introducción (la teoría macroscópica y la pregunta de si vale) → Modelo y
  métodos → Resultados por observable o por régimen → Discusión (contra la teoría y los
  experimentos) → Conclusión **enumerada por régimen de velocidad**.
- **Métodos completos y breves:** potencial y corte, N y diámetro en nm, modelo del
  sustrato (rígido/Langevin, capas fijas, tamaño), equilibración y T, integrador y dt,
  rango de v, número de realizaciones.
- **Extensión:** cartas de 3–4 mil palabras (PRL, 3–4 figuras); artículos regulares de
  5–10 mil palabras con 10–25 figuras.
- **Voz:** afirmaciones acotadas al régimen («para v < 0.15…»), mecanismo con nombre,
  comparación explícita con la literatura previa.

---

## 5. El borrador v3 frente a ese género

v3 es un artículo de **enseñanza** (RBEF): pregunta «¿a dónde se va la energía?», cuatro
canales, equipartición con N_c^ef, rebotes sucesivos, adhesión y actividades para el aula. Lo
que tiene y lo que le falta, medido contra §1–4:

| Elemento del género | v3 | Lo que haría falta |
|---|---|---|
| Pregunta contra una teoría macroscópica | Implícita (equipartición) | **Hertz para el contacto + Hunter para α_surf**: ya tenemos R ≈ 1 sin parámetros (D-013) |
| Reparto por canales vs. v | **Sí, es el corazón** | Rehacer con losa convergida (D-012/D-013: (8,8,6) subestima α_surf 28–47 %; a v = 0.67 ni la (16,16,10) converge) |
| Medir el sustrato | **Sí (raro en la literatura)** | Es la novedad: decirlo frente a Jung/Awasthi/Saitoh, que usan sustrato rígido o absorbente |
| Regímenes con umbral | Parcial (sólida para v ≲ 1.7, fusión en v ≈ 2) | Nombrar los regímenes, con diagnóstico estructural (B.4 ya lo tiene) |
| Número adimensional | No | v/c_L, o E₀ por átomo frente a la energía de cohesión |
| Estadística | 5 orientaciones en N_c^ef | Barras de error en α(v); B1 mostró dispersión de ~0.03 entre semillas |
| Conversión a argón | Sí (CLAUDE.md) | En métodos |
| Comparación con Jung/Chen/Awasthi/Valentini | Casi nula (cita Awasthi 2007) | Párrafo de antecedentes y discusión |
| Actividades para el aula | Sí | Se van si el destino es una revista de investigación |

**La novedad defendible en el género de investigación:** en la literatura revisada, el
sustrato es rígido o absorbente y la energía que recibe no se mide (salvo Chen 2009, en otro
régimen). Aquí (i) se cierra el balance de los canales con un sustrato dinámico, (ii) α_surf
se predice sin parámetros con Hunter a partir de la fuerza de contacto medida (R ≈ 1), y
(iii) la mayor parte de la energía disipada queda en la bola (f_ball → 1), lo que contradice
la intuición macroscópica de que «se va al piso».

## 6. Lo que hay que decidir antes de reescribir

1. **Destino:** seguir en la RBEF (enseñanza; entonces el modelo son artículos de la RBEF y
   del Am. J. Phys., no los de esta lista) o pasar a una revista de investigación (PRE,
   J. Aerosol Sci., J. Nanopart. Res., EPJ D), que es el género analizado aquí. No consta qué
   respondió Gonzalo a la pregunta de noviembre («¿enviamos a la RBEF?»).
2. **Números:** cualquier versión necesita la partición rehecha con una losa convergida,
   con al menos la (24,24,14), y la convergencia a v baja sigue abierta.
3. **Hunter en el paper:** el nivel (R ≈ 1) es robusto; la forma en v depende de D-014 (en
   curso).
