# Pregunta activa

> Este archivo tiene UNA pregunta. Si hay dos, una de las dos es un desvío.
> Se actualiza cuando la pregunta se responde o cuando Gonzalo cambia el rumbo.

**Última actualización:** 2026-09-11 (τ_th ajustado por fin, con controles.
Pendiente τ_th(v) = −0.53 ± 0.69 → dirección de H1 pero NO significativa.
**Potencia del test = 28 %**: el resultado plano no es evidencia de H0, es falta
de resolución. Cuello de botella identificado: el punto de v = 1.14.)

---

## La pregunta

**¿La energía que entra a la superficie es sonido coherente o calor, y dónde
está la frontera entre ambos?**

Mandato de Gonzalo tras la reunión de julio 2026: *estudiar la superficie, la
onda de sonido y el calor*. Su hipótesis explícita: **frente coherente, estela
térmica**.

**H1 (Gonzalo).** La energía entregada a la superficie se separa en un frente
balístico que conserva coherencia mecánica y una estela que termaliza detrás,
con una constante de tiempo τ_th del orden del tiempo de dispersión fonónico.
La firma que la hace falsable: **τ_th se acorta al aumentar la velocidad de
impacto**, porque la anarmonicidad escala con la amplitud.

**H0 (la nula que hay que batir).** No hay termalización en la ventana: todo es
transitorio elástico lineal + campo difuso tipo Weaver. τ_th es **independiente
de la velocidad de impacto**.

**El discriminador es τ_th(v), no el valor de τ_th en una corrida.**

### Forma operativa — EN DISPUTA

Han caído dos candidatos en dos semanas:

- **η** (anisotropía radial). Refutado por medición el 2026-08-09: mide
  polarización, no coherencia. Correlaciona a 0.9989 con la predicción de una
  onda 100% coherente que tenga la ρ_a medida. Cerrado.
- **χ = E_coh/(E_coh+E_term)** (descomposición de MD de choque). Medido el
  2026-08-09: **no converge**. Varía un factor 4.4 según el tamaño de celda,
  monótonamente y sin plateau. No es un número.

- **C(d) = ⟨v̂_i·v̂_j⟩** (correlación de dirección). El decaimiento
  τ ≈ 0.25 τ que dio el 2026-08-09 **está retirado el mismo día**: era ceguera a
  la amplitud. Ver objeción 8, cerrada abajo.

Candidato vivo: **C_amp(d) = Σ(v_i·v_j)/Σ(|v_i||v_j|)**, que pesa por amplitud y
sigue acotada en [−1,1] (Cauchy-Schwarz término a término). Es el único
estimador que ha sobrevivido a su propia objeción. Con él, en esta corrida:
**ξ = 2.12 σ** (~2 vecinos), C ≈ 0 más allá de 4 σ, y plano en el tiempo.

## Estado — 2026-09-11

**El discriminador está a un comando de distancia, y ese comando no se ha
corrido.**

Las tres velocidades existen desde el 2026-08-12/13 (batch `_zfull`, 22 GB,
5 h 37 min de cómputo), y las tres están analizadas. Nada de esto estaba en la
bitácora hasta hoy.

| corrida | v_imp [σ/τ] | ξ al pasar el frente | ξ_estela | semivida (a ojo) | eco de fondo vuelve |
|---|---|---|---|---|---|
| `ondas_N79_profunda_h28.15_zfull` | **1.140** | 2.38 σ | 1.65 σ | ~2.0–2.5 τ | 11.20 τ |
| `ondas_N79_profunda_h56.93_zfull` | **1.672** | 4.14 σ | 1.53 σ | ~2.0–2.5 τ | 14.00 τ |
| `ondas_N79_profunda_h79.03_zfull` | **1.986** | 3.97 σ | 1.39 σ | ~2.0–2.5 τ | 10.50 τ |

(v_imp = max|Vcmz| antes del contacto, leída de `bounce.dat`. Rango en v: ×1.74.
Piso común 1.12 σ = primer vecino 1.10 σ en las tres. Logs:
`data/outputs/activo/coherencia_frente_estela_0953.log` y
`data/outputs/activo/eco_fondo_zfull_0712.log`.)

**Objeción 9 — CERRADA por medición el 2026-08-13.** La losa profunda (Nz=40,
57.3 σ móviles) da una ventana limpia de 10.5–14.0 τ contra un forzamiento de
3.2 τ. La condición que era imposible ya no lo es, y lo está en las tres
alturas, no en una.

**Lo que se puede decir hoy y lo que no.** ξ_0 — la coherencia con la que nace
el frente — **sí** depende de v (2.38 → 4.14 → 3.97 σ). La semivida de la caída
**no parece** depender de v. Pero está leída a ojo sobre bins de 0.5 τ, y el
efecto que H1 predice sobre este rango de v es del mismo orden que ese bin. **No
es una medición de τ_th(v); es una lectura que no puede distinguir H1 de H0.**

`scripts/ajustar_tau_th.py` (escrito el 13-ago, commiteado el 31-ago en 7ad33b8)
hace el ajuste real sobre los `.npz` que ya existen, y además imprime
pendiente/error de τ_th(v) con el criterio |pendiente/σ| < 2 ⇒ no distinguible
de cero. **Nunca se ejecutó:** no hay ninguna salida suya en el árbol.

---

## Estado — 2026-08-09

**La pregunta NO está contestada. Lo que se sabe hoy es POR QUÉ no se puede
contestar con las corridas existentes.**

Tres tiempos medidos que chocan (todos de `ondas_N79_libre`):

| | valor | medido en |
|---|---|---|
| duración del forzamiento (contacto bola-superficie) | **3.20 τ** | `medir_pulso_contacto.py` |
| vuelta del eco del fondo rígido | **1.80 τ** | `medir_eco_fondo.py` |
| salida del frente de la zona de contacto (~10 σ) | **~1 τ** | `medir_polarizacion_frente.py` |

**La ventana limpia (1.8 τ) es más corta que el forzamiento (3.2 τ).** No se
mide un tiempo de termalización en una ventana más corta que la inyección. Y
dentro de ella el frente no se ha separado de la fuente: frente y estela son la
misma región.

**La restricción que manda es la profundidad de la losa (4.65 σ), no el ancho de
la caja (124 σ).** La superficie se agrandó en la dirección equivocada: el eco
lateral no vuelve hasta ~13 τ; el vertical vuelve a 1.8 τ.

### Números firmes de esta corrida

- velocidad del frente **4.76 σ/τ** (no 8.28; ese es el longitudinal de volumen
  de `equiparticion_y_virial.tex`)
- ρ_a = rms(v_z)/rms(v_ρ) = **1.71 ± 0.62** en el frente
- las dos anteriores son firmas independientes de **onda de Rayleigh**
  (c_R ≈ 0.5–0.55 c_L, ρ_a ≈ 1.5 para ν ≈ 0.25–0.3)
- τ_c (FWHM del pulso) = **2.10 τ**; λ_L = c_L τ_c = **17.4 σ**
- ξ (longitud de correlación de velocidad) = **3.38 σ** = 3.1 vecinos
- R_lateral ≈ **1**, R_fondo = **1**: ambos bordes reflejan todo
- ω_Debye = **33.1 τ⁻¹**; el dump a 0.25 τ está aliaseado por 2.6×

### Corregido en el registro

- **Cuáles corridas son periódicas y cuáles no** (el 2026-08-08 esto quedó mal
  anotado como "ninguna es periódica", y no es así):
  - `ondas_N79_grande` (jul 21, 18:12): **`boundary p p f`, SÍ periódica.** Es la
    corrida donde se observó el rebote por las imágenes periódicas, que es lo
    que motivó toda esta línea. La observación original era correcta.
  - `ondas_N79_libre` (jul 21, 19:18) y `ondas_N79_esponja_v2`: `boundary s s f`,
    header del dump `ss ss ff`. Aquí el eco lateral es de **borde libre**, no
    wraparound — y refleja igual de bien (R≈1, medido).
  O sea: se pasó de periódica a libre para matar el eco, y no lo mató, porque un
  borde libre también refleja del todo. Lo que sí cambió es *cuándo* vuelve.
- `ondas_N79_esponja_v2` sigue retirada (bug de `units`, ver 2026-08-08). El bug
  **ya está corregido** en `lammps/in.bounce_cluster` y el input lleva ahora un
  bloque de verificación probado contra la versión con bug.

## Objeciones

**Objeción 8 — CERRADA el 2026-08-09, y se llevó por delante el resultado.**
Con el estimador pesado por amplitud, el decaimiento τ ≈ 0.25 τ **no existe**:
es ruido en torno a cero desde el primer frame. Comparación en el mismo dato,
⟨C⟩ en 8–15 σ:

| t − t_imp | 0.05 | 0.30 | 0.55 | 0.80 | 1.05 | 1.30 |
|---|---|---|---|---|---|---|
| dirección | +0.500 | +0.390 | +0.188 | +0.061 | +0.022 | −0.007 |
| **amplitud** | −0.004 | −0.080 | +0.102 | +0.010 | +0.059 | +0.013 |

Lo que decaía eran los átomos **quietos** del campo lejano: sus velocidades
minúsculas están débilmente alineadas por el campo elástico cuasiestático de la
bola apoyándose, y el estimador de dirección los pesa igual que a los del
frente. Exactamente el defecto que la objeción 3 le achacaba a η, reintroducido
sin querer y detectado sólo al construir el estimador alternativo.

**Lo que queda medido, con el estimador bueno:** ξ = 2.12 σ, C ≈ 0 para d > 4 σ,
sin dependencia temporal. Dentro de la ventana accesible, la energía que entra a
la superficie **no tiene estructura coherente más allá de ~2 distancias
interatómicas**. Eso suena a "todo calor", pero **no es una respuesta a la
pregunta de Gonzalo**: la ventana no es válida (forzamiento activo, eco del
fondo a 1.8 τ, frente sin separarse de la fuente). Es una medición del campo
cercano de una fuente todavía encendida.

**Objeción 10 — ABIERTA. Resolución temporal.** El dump de las corridas `_zfull`
es cada **0.25 τ** y la caída dura ~2 τ: son ~8 puntos por decaimiento, y el
colapso multi-anillo los agrupa en bins de 0.5 τ con n=6. La propia sesión del
2026-08-10 ya había pedido 0.1 τ "para el sweep" y las corridas se hicieron a
0.25. Si el ajuste devuelve τ_th sin diferencia entre las tres, hay que saber
antes si esta resolución podría resolverla: no vale concluir H0 con un
instrumento que no ve el efecto.

**Objeción 11 — ABIERTA. Contaminación lateral al final de la ventana.** En las
tres corridas r_frente se satura en **61.8 σ** (semiancho de la caja) a partir de
t−t_imp ≈ 8.75 τ, y ahí ξ_frente sube (h56.93: 4.69 → 5.20) antes de caer. Esos
frames son frente reflejado, no frente. Hay que verificar que el ajuste los
excluye o que su exclusión no mueve τ_th.

**Objeción 12 — ABIERTA. Las tres no se analizaron sobre la misma ventana.**
tmax fue 10 / 13 / 10 τ para h28.15 / h56.93 / h79.03, y el eco vuelve a 11.2 /
14.0 / 10.5 τ. La corrida más rápida es la de ventana más corta. Si τ_th
resultara decrecer con v, **la ventana también decrece con v**: es la primera
forma en que el resultado que confirma H1 podría ser artefacto. La segunda es la
objeción 11. Ambas se descartan hoy, sin cómputo nuevo, re-ajustando las tres
sobre una ventana común (edad ≤ 6 τ, que es donde hay datos en las tres).

**Objeción 7 — ABIERTA. χ no tiene plateau.** Factor 4.4 entre ℓ = 1.55 y
6.20 σ. Sin una ℓ con n ≫ 1 y a la vez ℓ ≪ λ, χ no es reportable. Agravante: λ
no está medida — C(d) no resuelve ninguna onda periódica.

**Objeción 9 — ABIERTA, estructural.** La ventana limpia es más corta que el
forzamiento. No se arregla con análisis; requiere losa profunda con esponja de
fondo.

**Objeciones 1, 4, 5, 6 — CERRADAS el 2026-08-09.** Ver `sesiones/2026-08-09.md`.
**Objeción 2 — CERRADA el 2026-08-03.**
**Objeción 3 — CERRADA por obsolescencia** (η retirado).

## Lo siguiente

**Un solo paso, y es post-proceso de datos que ya están en el disco:**

```bash
python3 scripts/ajustar_tau_th.py | tee /tmp/tau_th_$(date +%Y%m%d).log
```

Tarda segundos, no toca las trayectorias (lee los tres
`fig_coherencia_frente_estela.npz`) y devuelve exactamente el discriminador:
τ_th por altura con su error, y la pendiente de τ_th(v) con su propio error.

**Qué hacer con el número, antes de creérselo:**

1. Si |pendiente/σ| < 2 → no se distingue de cero → **H0 sobrevive**, pero sólo
   si antes se contesta la objeción 10: ¿un cambio de ×1.74 en τ_th sería
   visible con 8 puntos a 0.25 τ? Se responde sin cómputo nuevo, submuestreando.
2. Si la pendiente es negativa y significativa → **H1**, y entonces hay que
   descartar las objeciones 11 y 12 antes de llamarlo resultado: re-ajustar las
   tres sobre edad ≤ 6 τ y con los frames de r_f = 61.8 σ excluidos. Si la
   pendiente sobrevive a eso, es un resultado.
3. El resultado, sea cual sea, entra en `sesiones/` el mismo día. Los 29 días
   entre la medición del 13-ago y su registro son la razón por la que hoy hubo
   que reconstruir el estado desde los logs.

**Lo que NO hay que hacer todavía:** más corridas. Hay 22 GB de las tres
velocidades sin exprimir y el discriminador no se ha calculado ni una vez.
Cualquier altura nueva es cómputo antes de haber leído lo que ya se pagó.

## Lo que NO es la pregunta activa

- El manuscrito RBEF (`borrador_rbef_v2.tex`): cerrado salvo la ronda 3.
- `onda_vs_calor_fonones.tex`: **no tocar**. La línea 440 dice "η no medido
  todavía"; hoy sabemos que η además no sirve. Reescribir la Sec. 6 es trabajo
  para cuando haya un observable que sobreviva.
- Canales de energía, N_c, f_ball, equipartición, sweep en N: terminado.
- Material de reunión, videos, comparaciones con 2012: producto.
- Fronteras GLE/PML exactas, SED completo, TTM: ver `ideas_aparcadas.md`.
- Videos del corte transversal (`render_corte_transversal.py`, modos `ke`, `vz`,
  `chi`, commits 81c22d5 y e54c4c2 del 10-ago): **producto**, y salieron el
  mismo día que el resultado ξ frente/estela. Se retoman cuando haya
  destinatario y fecha. Ver `ideas_aparcadas.md`.
