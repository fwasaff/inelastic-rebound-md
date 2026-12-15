# Lecturas — frontera sonido coherente / calor tras impacto de cúmulo

**Iniciado:** 2026-12-14. Complementa `estado_del_arte.html` (2026-09-11), que cubre teoría
cinética, Cattaneo, segundo sonido y coherencia de fonones desde MD. Este archivo cubre lo que
faltaba: **(1) trabajos que hacen algo parecido a lo nuestro** (impacto de cúmulo + qué pasa en
la superficie) y **(2) la base lineal** (energía radiada por una fuerza de contacto).

PDF y texto extraído en `docs/literatura/pdf/<clave>/` (fuera de git, ver `.gitignore`).

Estado de lectura: **L** = leído completo; **P** = leído en las partes relevantes;
**R** = solo resumen; **—** = no conseguido.

---

## Hallazgo principal de esta ronda

**La fórmula de Hunter (1957) convierte el «surrogate lineal» en una integral sobre datos que ya
tenemos.** La energía que una fuerza normal transitoria F(t) radia como ondas elásticas a un
semiespacio isótropo es (Hunter 1957, ec. 20; transcrita en Hutchings 1979, ec. 9):

```
W = 8β(1+ν)/(ρ₀ C₀³) · [(1−ν²)/(1−2ν)]^{1/2} · ∫₀^∞ ω² |F(ω)|² dω
```

- C₀ = velocidad de barra delgada √(E/ρ); β depende solo de ν (β = 0.537 para ν = 1/4).
- **Solo importa la historia de la fuerza total F(t)**, no la distribución de presión
  (argumento de Saint-Venant, Hutchings §3). Nosotros medimos F(t) = fuerza bola–superficie.
- Coincidencia útil: el cristal LJ cumple la relación de Cauchy (C₁₂ = C₄₄, D-010), y un
  sólido isótropo de Cauchy tiene **ν = 1/4 exactamente**, el caso tabulado por Hunter y
  Miller–Pursey.
- Reparto Miller–Pursey (1955) para ν = 1/4: **6.9 % P, 25.8 % S, 67.4 % Rayleigh**.

**Qué permitiría:** W_lineal(v) / E₀ comparado con α_surf(v) medido, corrida por corrida. Si
coinciden, la superficie responde linealmente y b viene de la fuente; un exceso
α_surf − W_lineal/E₀ que crezca con v es la firma no lineal. Para el frente (no la energía
total), el mismo F(ω) da el espectro radiado.

**Leído en el original (Hunter 1957, ecs. 15–21; 2026-12-14):**
- Convención de Fourier (ec. 21): **f(ω) = (2π)⁻¹ ∫ f(t) e^{−iωt} dt**, con f(t) la fuerza
  total. Con esa convención vale la ec. 20 tal como está arriba.
- β(ν = 1/4) = 0.5374 (de M.P. II); β(1/3) ≈ 0.415.
- **Límite de validez (ec. 15): k₁a = ωa/c_L ≪ 1** (radio de contacto pequeño frente a la
  longitud de onda: aproximación de fuerza puntual). Para nosotros a ~ 1.5–2 σ, ω ~ π/τ_c ~
  1.5 τ⁻¹, c_L = 9.53 σ/τ → k₁a ~ 0.3. Aceptable, no holgado.
- Hunter avisa (§4) que su fórmula vale solo si **la primera onda reflejada no vuelve al
  contacto antes de que termine el impacto**; con espesores menores rige la teoría de
  flexión de placas (Zener 1941). Ver el criterio de Wu abajo.
- Hertz: λ = 1.04 (V₀/C₀)^{3/5} (acero–acero), 1.27 (V₀/C₀)^{3/5} (acero–vidrio).
- Reed (1985, citado por Wu) estima 4.5 veces más que Hunter; el FEM de Wu queda entre ambos,
  más cerca de Hunter. **Hunter es una cota inferior razonable, no exacta.**

**Cuidados que quedan:**
1. **Losa finita (el más serio).** Criterio de Wu et al. 2005: N_e = T_c/T₁, T₁ = 2L/c_L.
   Con N_e > 1 la radiación cae a < 3 % (la onda vuelve y se reabsorbe en el contacto); con
   N_e < 1 vale Hunter. Para nuestras losas (L = N_z·a₀, c_L = 9.53; T_c = 2.1 τ FWHM o
   3.2 τ al 5 %):

   | losa | L (σ) | T₁ (τ) | N_e (T_c = 2.1) | N_e (T_c = 3.2) |
   |---|---|---|---|---|
   | 8×8×6 | 9.3 | 1.95 | 1.08 | 1.64 |
   | 16×16×10 | 15.5 | 3.25 | 0.65 | 0.98 |
   | 24×24×14 | 21.7 | 4.55 | 0.46 | 0.70 |

   **Hipótesis (no verificada) que explica D-012 B2:** en la losa 8×8×6 la onda reflejada en
   el fondo vuelve durante el contacto, así que α_surf sale bajo (0.077 y 0.156). En 16×16×10,
   N_e ≈ 1 y en 24×24×14, N_e < 1. Como el contacto dura más a v baja, la convergencia debería
   llegar antes a v alta. Eso es lo que se observó: 16→24 da +0.003 a v ≈ 2 (converge) y
   +0.011 a v ≈ 1 (no converge). Para confirmarla hace falta T_c medido a cada v.
2. Dispersión de red a ω altas (cuánto de ∫ω²|F|² cae cerca de la frontera de zona).
3. Anisotropía cúbica: Hunter es isótropo; c_L = 9.53 es la de [001].
4. Reflexiones laterales: con condiciones periódicas en x, y la onda de Rayleigh vuelve en
   L_x/c_R (16×16: 24.8/5.26 ≈ 4.7 τ), después del contacto, así que no afecta a W pero sí al
   campo posterior.

Para v ≪ c, Hunter da una fracción radiada es pequeña y escala como (v/C₀)^{3/5} con contacto de
Hertz. Nuestro α_surf (losa 16×16×10) crece como ~v^0.9 (estimación con 1 corrida por altura,
no es un resultado).

---

## Fichas

### Valentini & Dumitrică 2008, J. Nano Res. 1, 31 — **L**; y PRB 75, 224106 (2007) — **P**
(la versión PRB repite lo mismo con más detalle: el «fonón» es «un modo fonónico transversal
coherente» de la partícula; mismos dos valores de ζ; añade un mapa 3D de energía cinética)
- **Sistema:** esfera de Si (r = 5 nm, 31 075 át., Tersoff) sobre Si(001), 550–1640 m/s
  (+ 2200 m/s a 10 K). Sustrato con **capa de Langevin absorbente** (10 capas) + 2 fijas.
- **Qué miden:** radio de contacto (Hertz a ~v^{2/5} bajo 500 m/s; ~v^{1/2} arriba), energía
  de adhesión, T_p(t) y mapa T(x), presión de contacto, coordinación (fase β-Sn).
- **El «fonón superficial coherente»:** es la **oscilación del CM de la partícula pegada a la
  superficie**, medida en v_CM(t), no una onda en el sustrato. Ajustan oscilador amortiguado:
  ζ = 0.04 a 550 m/s, **ζ = 0.37 a 1640 m/s**. Solo dos puntos.
- **Por qué se amortigua más a alta v:** transformación de fase diamante → β-Sn en la partícula
  (presión de contacto 13–18 GPa), seguida de amorfización. El calor queda en la partícula;
  «el sustrato casi no se ve afectado».
- **Para nosotros:** (a) **no** es un precedente de medir la coherencia de la onda en el
  sustrato; el sustrato absorbe las ondas por diseño. (b) Sí es un precedente de «la
  disipación crece con v y la causa es un cambio de estado de la partícula», que es nuestra
  objeción de la fusión de la bola (B.4). Si H1 se sostiene, tiene que salir de corridas con
  bola sólida. (c) Corrige la lectura del 2026-10-08 (LeapSpace): no hay tiempo de vida en
  función de v de una onda del sustrato.

### Dinh, Fehrer, Reinhard, Suraud 2007, EPJ D — **P**
- **Sistema:** Na₆–Na₉ (TDLDA-MD) sobre Ar(001); sustrato **diminuto**: 8×8×6 = 384 Ar,
  2 capas fijas (4 activas), periódico en x, y.
- **Qué miden:** transferencia de energía cinética, T_kin del cúmulo, T_kin del sustrato
  separada en «hemisferio de impacto» y «resto».
- **Resultados:** >90 % de la energía pasa al Ar en <0.5 ps; la perturbación recorre el
  sustrato **a la velocidad del sonido** (20–30 a₀/ps) y rebota en las capas fijas (revive la
  KE del cúmulo unos ps después). La relajación de T_local hacia T_global tarda **~5 ps en
  los casos débiles y más que la simulación en los fuertes**: el tiempo de relajación
  **crece** con la energía. En el sustrato, KE ≈ PE (salvo la energía más alta).
- **Para nosotros:** la misma imagen cualitativa de frente + estela, pero con el **signo
  opuesto a H1** en la dependencia con la energía. Con un sustrato de 4 capas activas y
  reflexiones, su «relajación» es equilibrado local→global en una caja, no pérdida de
  coherencia. Citarlo como contraste, no como apoyo.

### Saitoh & Hayakawa 2010, «Motion of a free-standing graphene…» (arXiv 0911.3680) — **P**
(cap. 2 de la tesis de Saitoh 2011)
- **Sistema:** Ar₅₀₀ sobre grafeno suspendido (16 032 C), 158–790 m/s.
- **Qué miden:** deflexión ζ(r, t) vs. teoría lineal de placa forzada con (a) presión de
  Hertz y (b) punzón plano impulsivo; perfil T(x, y) en celdas 64×64, promedio de 20 muestras.
- **Resultados:** la teoría lineal reproduce ζ(r, t) a 158 y 316 m/s **con el impulso F
  ajustado** (no medido). A ≥ 474 m/s deja de valer porque **el cúmulo se fragmenta** (cambia
  la fuente). El calor se analiza por separado (mínima disipación, solo el inicio).
- **Para nosotros:** es el **antecedente metodológico del surrogate** (MD vs. respuesta lineal
  forzada), en 2D. Dos diferencias a nuestro favor: nosotros medimos F(t) en lugar de
  ajustarla, y tenemos un sólido 3D. Mismo aviso que Valentini: cuando falla, falla por la
  fuente.

### Hutchings 1979, J. Phys. D 12, 1819 — **L**
- Extiende Hunter al impacto plástico. Fracción radiada típica: unos pocos %. Ec. (9) arriba;
  α(e) en función del coeficiente de restitución; ~67 % de lo radiado va en Rayleigh.
- **Para nosotros:** la fuente de la fórmula de trabajo, con la justificación de
  Saint-Venant.

### Awasthi, Hendy, Zoontjens, Brown 2006 (PRL) y 2007 (PRB 76, 115437) — **P**
- Icosaedros LJ (147–561) sobre losa FCC(111) LJ de 11.7 × 11.3 × 10.3 σ, 15 capas
  dinámicas; **solo 1344 átomos newtonianos, 5846 de Langevin** que «absorben la energía del
  impacto».
- Miden adhesión / reflexión vs. número de Weber; reconocen que «una proporción significativa
  de la energía incidente se disipa en el sustrato», pero no la cuantifican.
- **Para nosotros:** el sistema más parecido al nuestro (LJ/LJ, v* ~ 0.2–3.2), con la
  superficie usada como sumidero. Awasthi 2007 ya se cita en el manuscrito RBEF.

### Saitoh & Hayakawa 2009 (PTP), Saitoh et al. 2010 (PRL), Kuninaka & Hayakawa 2009, 2012 (PRE), Nietiadi et al. 2022 (Sci. Rep.) — **R/P**
- Pared **rígida** (Saitoh 2009: «consideramos el sustrato como una superficie rígida») o
  choque cúmulo–cúmulo. Tema: restitución (negativa, >1), adhesión, rotación.
- **Para nosotros:** línea A. No miden energía en la superficie.

### Hunter 1957, J. Mech. Phys. Solids 5, 162 — **L** (ver «Leído en el original» arriba)

### Miller & Pursey 1955, Proc. R. Soc. A 233, 55 — **P** (escaneado)
- Tabla 2, disco circular que vibra normal a la superficie, ν = 1/4: **P 6.9 %, S 25.8 %,
  Rayleigh 67.4 %**. Confirmado en el original. (Miller & Pursey 1954, el campo y la
  impedancia de radiación, solo lo descargamos.)

### Wu, Li & Thornton 2005, Int. J. Impact Eng. 32, 593 — **P**
- FEM de una esfera elástica sobre un sustrato de profundidad L = 2R o 10R.
- **N_e = T_c/T₁ con T₁ = 2L/V_e.** Con N_e > 1 la pérdida por ondas es < 1–3 % y el
  tamaño no importa. Con N_e = 0 (sin reflexión) la pérdida es apreciable y escala como
  v^{3/5}, como predice Hunter (que la subestima algo); el modelo de Reed la sobreestima.
- **Para nosotros:** el criterio para decidir si la losa es un semiespacio y una explicación
  posible de D-012 B2 (tabla arriba).

### Farin et al. 2016, J. Sound Vib. 362, 176 — **P**
- Tres maneras de medir la energía radiada: flujo de energía y deconvolución (usan el
  **frente directo** y necesitan un sólido grande) y el **método difuso** (usa la coda y
  necesita un sólido pequeño). Las tres coinciden dentro de su error (40–300 %).
- **El campo difuso necesita al menos 30 reflexiones laterales en la placa de vidrio y 10 en
  el bloque.** En un campo difuso KE = PE y la coda decae como exp(−t/τ).
- **Firma de equipartición en la superficie (Sánchez-Sesma):** el cociente de amplitudes
  horizontal/vertical vale H/V_difuso ≈ 1.245 + 0.348ν, es decir **≈ 1.33 para ν = 1/4**.
- **Para nosotros:** (a) un criterio con respaldo bibliográfico para decir que el campo «es
  difuso»: H/V hacia 1.33, KE = PE y número de reflexiones. Ojo, H/V mide polarización igual
  que η, que ya cayó: sirve para probar **equipartición**, no coherencia. (b) Con 4.7 τ por
  vuelta lateral, nuestra ventana tiene pocas reflexiones; habría que contarlas antes de
  llamar «difuso» a nada.

### Chen et al. 2009, J. Nanopart. Res. 11, 589 — **P**
- Cúmulos **amorfos** de sílice (5 184–12 288 át.) sobre Si(001), **1500–4313 m/s**, con
  capas de termostato y capas fijas. El cúmulo se deforma mucho y queda pegado.
- «La duración del impacto depende solo del tamaño, no de v ni del ángulo»: la definen por las
  etapas de la curva de energía, en un régimen de deformación fuerte (análogo a una gota).
- Los incrementos de energía del sustrato se reportan como cocientes sobre |ΔK_trasl|; la
  mayor parte va a energía potencial del sustrato en la etapa de compresión.
- **Para nosotros:** **no contradice** que nuestro τ_c se acorte con v (Hertz: v^{−1/5}). Es
  otro régimen. Sirve como antecedente del reparto de energía con sustrato dinámico (línea A).

### Jung et al. 2010, J. Aerosol Sci. 41, 745 — **P**
- Partícula LJ de 1055 átomos contra **superficie estática** («extremadamente dura, no
  deformable»). Rotación a v baja y transición de fase sólido–sólido a v alta.
- **Para nosotros:** línea A; misma lección que Valentini (un cambio de estado de la partícula
  abre un canal de disipación). Sin fonones de superficie.

### Batgerel et al. 2018, EPJ Web Conf. 173, 06001 — **L** (4 pp.)
- Cúmulos de Cu sobre metales, 10–50 eV/átomo; T(x, t) en celdas de 55×55×30.
- «La MD predice **efectos de onda en el transporte de calor**, ausentes en la ecuación
  parabólica», anisótropos y alineados con los ejes cristalinos.
- **Para nosotros:** apoyo cualitativo a la lectura hiperbólica (Cattaneo) del documento de
  septiembre, en otro régimen (cráter, alta energía). No separa onda acústica de calor.

### Cleveland & Landman 1992, Science 257, 355 — **P**
- Ar₅₆₁ sobre NaCl(001) a 3 km/s: choque «nano» **dentro del cúmulo**, de ~1 ps de duración,
  con densidad, presión y temperatura cinética extremas. Clásico del área, pero no estudia la
  onda en el sustrato.

### Tesis de Saitoh 2011 — **R** (67 pp.; reúne los tres trabajos anteriores)

### Dinh, Reinhard, Suraud 2009, revisión (arXiv 0903.1004) — **R**
- Repite la imagen de 2007 («la perturbación inicial se propaga a la velocidad del sonido por
  todo el sustrato»).

---

## Patrón en la literatura (respuesta a «¿quién hace lo mismo?»)

1. **Comunidad de cúmulos LJ** (Awasthi, Saitoh, Kuninaka, Hayakawa, Nietiadi, Takato, Jung):
   la superficie es una **pared rígida** o un **baño de Langevin que absorbe la energía**. La
   energía que entra a la superficie se pierde por construcción y nadie la sigue.
2. **Quien mira el sustrato** (Valentini, Dinh, Saitoh-grafeno) lo hace de forma cualitativa
   o con sustratos pequeños, y cuando la respuesta deja de ser lineal la atribuye a **cambios
   en el proyectil** (fase β-Sn, fragmentación), no a anarmonicidad del sustrato.
3. **El continuo** (Hunter, Miller–Pursey, Hutchings, Farin) da la energía radiada a partir de
   F(t), y Farin la mide en el laboratorio separando el frente del campo difuso.

En lo revisado, **nadie compara la energía que entra a la superficie en MD con la predicción
lineal a partir de la fuerza de contacto medida, ni mide la coherencia del campo en el
sustrato en función de la energía del impacto.** Frase prudente para un paper: «en las
búsquedas realizadas no encontramos…».

---

## Descargas manuales

Las 10 se consiguieron el 2026-12-14 (en `pdf/<clave>/`): hunter1957, millerpursey1955,
millerpursey1954, valentini2007, chen2008, farin2015_jsv, wu2005, jung2010, batgerel2018,
cleveland1992. Miller & Pursey están escaneados (sin texto); leerlos como imagen.

---

## Ronda 2026-12-15 — técnicas para identificar la onda y separar coherente de térmico

Motivo: la línea B vuelve a ser la prioridad (ver `docs/bitacora/00_pregunta_activa.md`,
«Estado — 2026-12-15»). Fichas pendientes de escribir tras leer.

**Descargados** (`pdf/<clave>/`, fuera de git; versiones abiertas):
| clave | referencia | DOI | fuente |
|---|---|---|---|
| thomas2010 | Thomas et al., PRB 81, 081411(R) — SED | 10.1103/physrevb.81.081411 | figshare CMU |
| tamura1994 | Tamura et al., PRB 49, 17378 — enfoque de Rayleigh en (100) cúbica | 10.1103/physrevb.49.17378 | repositorio Hokkaido |
| stamper2026 | Stamper et al., Appl. Phys. Rev. — fonones de Rayleigh en nanodiamante (MD) | 10.1063/5.0325718 | arXiv 2410.07480 |
| feng2017 | Feng et al., PRB 95, 195202 — temperatura espectral de fonones | 10.1103/physrevb.95.195202 | arXiv 1703.10957 |
| zhang2021 | Zhang et al., PRB 103, 184307 — decaimiento de fonones onda/partícula | 10.1103/physrevb.103.184307 | arXiv 2003.02384 |
| liang2025_pysed | Liang et al., J. Appl. Phys. — pysed | 10.1063/5.0278798 | arXiv 2505.00353 |

**Pendientes (sin versión abierta; bajar con la cuenta de la universidad):**
| clave | referencia | DOI |
|---|---|---|
| maznev2003 | Maznev et al., Eur. Phys. J. B (2003) — ondas superficiales desde fuente puntual en cristales, (001) | 10.1140/epjb/e2003-00295-y |
| bescond1998 | Bescond et al., JASA (1998) — Green de semiespacio anisótropo, fuerza impulsiva | 10.1121/1.421071 |
| shugaev2020 | Shugaev et al., J. Appl. Phys. (2020) — MD de ondas superficiales no lineales | 10.1063/5.0013302 |
| larkin2013 | Larkin et al., J. Comput. Theor. Nanosci. (2013–14) — SED Φ vs Φ′ (argón LJ) | 10.1166/jctn.2014.3345 |
| latour2017 | Latour et al., PRB 95, 214310 — coherencia espacial vs temporal | 10.1103/physrevb.95.214310 |
| schelling2002 | Schelling et al., Appl. Phys. Lett. (2002) — paquetes de onda en MD | 10.1063/1.1465106 |

Relacionado, abierto, no bajado: Latour et al. 2014, «Microscopic description of coherent
transport by thermal phonons», arXiv 1311.5045 (antecesor de latour2017).
