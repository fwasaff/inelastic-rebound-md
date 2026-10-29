# P2 — Declaración previa (escrita ANTES de ejecutar cualquier test de P2)

**Fecha y hora:** 2026-10-15 16:48 −03 (antes de crear los scripts de P2 y de calcular
nada nuevo). Es un archivo nuevo. No se añadió a `decisions.md` porque el
investigador pidió no modificar las decisiones existentes durante P2; se propone
registrarlo como D-007 con su autorización.

**Lo ya visto (no ciego):**
- Auditoría §7.1: en h28.15, anillo [15, 25], 4 frames, restar la media del anillo
  cambia ξ_int por un factor de 3 a 8, y ξ_int depende de dmax (5.89 → 2.61 al pasar de 15 a 6).
- P1 §5: escalón de ξ_int cerca de edad/τ_c ≈ 1, y la recta común del frente cambia t*/τ_c.
- Los valores de ξ₁, ξ_int y τ_th de las 7 corridas (logs del proyecto).

Lo que **no** se ha calculado: ningún campo sintético; ninguna variante de anillo,
de media o de componente en otra corrida que h28.15; ningún umbral del frente
distinto del 15 %.

## 1. Qué se prueba

Objeto: la implementación **existente**. `correlacion()` y `xi_de()` se extraen
literalmente de `scripts/medir_coherencia_frente_estela.py` (por AST, sin modificar
el archivo), y `xi_integral()` se importa de `scripts/ajustar_tau_th_7v_int.py`. Los
parámetros son los de producción: bins de 0.25σ hasta 15σ, ≥ 200 pares por bin,
anillos fijos [15, 25], [30, 40] y [40, 50]σ, y la capa superior real (posiciones del
primer frame del dump de h28.15).

**Referencia independiente.** Cada campo sintético se genera como una suma de ondas
planas (random Fourier features) que se puede evaluar en cualquier punto. Hay dos
referencias que no usan el código bajo prueba:
- (R1) la propiedad analítica conocida ρ(d) del campo;
- (R2) la C_amp esperada para ese campo, calculada por Monte Carlo sobre pares de
  puntos a distancia **exacta** d, en posiciones continuas, sin red ni bins ni anillo.

## 2. Tests sintéticos y resultado esperado

Notación: ξ₁ = primer cruce de 1/e, ξ_int = ∫ C dd sobre los bins válidos (desde
~1.1σ). Velocidades dadas en la base local (v_ρ, v_φ, v_z), con componentes
independientes de igual varianza, salvo que se indique otra cosa.

| Test | Campo | Propiedad conocida | Resultado esperado si ξ es un estimador válido de escala | Qué cuenta como fallo |
|---|---|---|---|---|
| B1 | Campo gaussiano con media cero, ρ(d) = exp(−d²/2ℓ²), ℓ ∈ {1, 2, 3, 5}σ | Cruce de 1/e de ρ en √2·ℓ; escala integral ℓ√(π/2) | ξ₁ ≈ cruce de la referencia R2 (que puede diferir de √2ℓ porque C_amp ≠ ρ); sesgo < 20 % y CV entre realizaciones < 30 % para ℓ ≤ 3 | Sesgo > 20 % o CV > 30 % con ℓ ≤ 3 |
| B2 | B1 con ℓ = 3 más ruido blanco por átomo; fracción de potencia del ruido f_n ∈ {0, 0.1, 0.3, 0.5, 0.7, 0.9} | La escala coherente ℓ **no cambia**; solo cambia la fracción coherente | Si ξ midiera solo escala, no cambiaría con f_n. **Espero que sí cambie** (ξ₁ cae al piso de censura cuando (1 − f_n)·C ya no supera 1/e; ξ_int ∝ (1 − f_n)) | Se registra como fallo de «estimador de escala» si ξ cambia > 20 % con f_n a ℓ fijo |
| B3 | Ruido blanco puro, media cero | Sin correlación para d > 0 | ξ₁ = 1.125 (el primer bin; censurado), ξ_int ≈ 0 | ξ₁ > 1.5 o \|ξ_int\| > 0.3 en más del 5 % de las realizaciones |
| B4 | (a) ruido blanco + traslación uniforme, fracción de potencia f_m ∈ {0.05, 0.2, 0.5}; (b) B1 (ℓ = 3) + traslación | (a) no hay estructura espacial salvo la constante; (b) la escala es ℓ | Sin restar la media: C(d) ≈ meseta de altura ~f_m, así que ξ₁ queda censurado o en NaN según si f_m supera 1/e, y ξ_int ≈ f_m × 13.9. Restando la media: se recupera B3 y B1 (con un sesgo negativo esperado por restar la media muestral) | Que la versión sin restar sea independiente de f_m, o que la versión restada no recupere B3 |
| B5 | Campo de ondas isótropo con número de onda fijo, λ ∈ {6, 10, 17}σ (ρ = J0(kd), oscila y cambia de signo) | Cruce de 1/e de J0 en kd ≈ 1.75, es decir 0.28λ; ∫₀^∞ J0 = 1/k | ξ₁ ≈ 0.28λ (la docstring dice «λ/2»: se contrasta). ξ_int depende del corte dmax y oscila con él | Que ξ₁ difiera > 20 % de la referencia R2 |
| B6 | **Pulso radial determinista** sin pérdida de fase: v_z = A(r)·g(t − r/c), g gaussiana con τ_eff = T, A ∝ r^(−1/2), c = 6σ/τ, v_ρ = 0.5·(la derivada normalizada); más un fondo de ruido blanco estacionario de rms σ_b/A(r₀) ∈ {0.03, 0.1, 0.3}; T ∈ {1.78, 2.23, 2.61, 3.20, 3.58} τ (rango de τ_c en P1). Muestreo a 0.25 τ, edad con el mismo detector de frente (umbral del 15 %), y el mismo Tobit (edad ≤ 6 τ) | **No hay decoherencia por construcción**: cualquier «decaimiento» de ξ es cinemático (el pulso sale del anillo y queda el fondo) | Es el test de H3. **Si τ_app ∝ T** a σ_b fijo, el paso cinemático basta para producir τ_th ∝ τ_c, y la caída de ξ no es evidencia de pérdida de fase. Si τ_app no escala con T (por ejemplo, si lo fija el tránsito del anillo), H3 **no** explica τ_th ∝ τ_c | No es un test de aprobado/suspenso del estimador; se reporta la pendiente de ln τ_app frente a ln T con su IC. **No se ajustan σ_b ni c a la MD** |

Número de realizaciones: 40 por punto (B1–B5) y 10 por punto (B6). Semillas fijas.

Muestreo temporal (B6): se compara τ_app con muestreo de 0.25 τ y de 0.05 τ.

Bochner: solo se evalúa sobre la **covarianza con la media restada y normalizada
por la varianza** (estimador estacionario), mediante su transformada de Hankel 2D
truncada en dmax. Se calibra primero con B1 (donde la verdad es definida positiva),
para saber cuánta negatividad produce solo la truncación. C_amp **no** es una
covarianza (es un cociente de sumas, con bases locales), así que a C_amp no se le
aplica el test.

## 3. Sensibilidad en datos reales (Parte C)

Se procesan las **7** corridas en una pasada por trayectoria, que extrae tanto el
perfil radial de KE para el frente como C(d) para todas las variantes. El análisis
de ξ se reporta como mínimo en h10 (v baja), h28.15 y h140 (v alta), y la tabla
completa en las 7.

Variantes, **todas reportadas** y ninguna elegida por ajuste:
- **V0:** la existente. Se valida que reproduce `C_X` del `.npz` (criterio: máx|ΔC| < 1e−4).
- **V1:** C_amp restando la media del anillo en base local (el modo axisimétrico uniforme).
- **V2:** covarianza normalizada (media restada, dividida por la varianza; C(0) = 1).
- **V3:** C_amp solo con v_z.
- **V4:** C_amp restando el perfil azimutal medio v̄(r) en anillos de 1σ (quita todo el campo axisimétrico).
- Además se guarda la fracción de KE en el campo axisimétrico, f_axi = KE(v̄(r))/KE.
- Anchos de anillo de 5, 10 y 15σ con radio exterior 25, 40 y 50σ; dmax de 6, 10 y 15σ (solo afecta a ξ_int y a los NaN de ξ₁).

τ_th se recalcula con el Tobit existente para V0–V4 y por ancho de anillo, con la
misma edad, y se informa el exponente b′ frente a τ_c **solo como descripción**: no
se adopta ninguna variante en P2.

## 4. Frente de energía (Parte D, separado)

- Mismo detector (el bin más externo con perfil ≥ u × el máximo del perfil, 60 bins
  de igual área, solo frames con r_f > 15 y sin saturar) con u ∈ {0.10, 0.15, 0.20, 0.30}.
- Ventana: hasta el primer frame saturado (r_f en el último bin), por umbral.
- Modelos por umbral: (M1) pendiente e intersección propias de cada corrida;
  (M2) pendiente común con intersecciones propias; (M3) recta común. Comparación por
  AIC y por un test F, **aclarando** que los residuos están cuantizados por los bins y
  autocorrelacionados en el tiempo (las σ formales son optimistas). Además, M1 por
  mitades temporales (¿el frente acelera?).
- Secundario: la trayectoria del **máximo** de KE fuera del cráter (r > 10σ), que no
  depende de umbral.
- **Regla de lectura:** «velocidad común» solo se acepta si M2 no es peor que M1 por
  AIC con **todos** los umbrales y la pendiente de M1 no tiene tendencia con v mayor
  que su incertidumbre. En otro caso: «no determinable» o «rechazada».
- No se identifica la velocidad del frente con una velocidad de fase ni de grupo.

## 5. Qué decidiría cada resultado

- Si B1–B5 muestran que ξ₁ recupera la escala solo en ausencia de ruido y de media, y
  que confunde escala con fracción coherente: **ξ no es una longitud de coherencia;**
  es una medida conjunta de escala y fracción de potencia en baja k. Se recomendará
  limitar la interpretación o sustituir el observable.
- Si B6 da τ_app ∝ T: la evidencia existente de «termalización» (caída de ξ) es
  compatible con una explicación puramente cinemática y no la apoya.
- Ninguno de estos resultados cambia la matriz viva sin autorización.

## Adenda 1 — 2026-10-15 17:10 −03 (POST HOC, tras una prueba de humo de B6)

**Qué se vio:** en la prueba de humo (1 realización, T = 2.61), el pulso suave de B6
tiene λ ≈ c·T ≳ dmax, así que C_amp no baja de 1/e dentro de 15σ mientras el pulso
está en el anillo. Por eso ξ₁ = NaN durante el paso, y producción descarta los NaN.
El Tobit del primer cruce queda degenerado (τ → 0, solo puntos censurados). Además,
con σ_b = 0.3 el detector del frente (15 % del máximo del perfil) se satura con el
fondo y la recta del frente no tiene sentido.

**Qué se mantiene:** B6 tal como estaba declarado se ejecuta y se reporta completo,
incluidos estos fallos.

**Qué se añade (exploratorio, declarado antes de ejecutarlo):** B6b = el mismo pulso
más una estructura fina **coherente**: un campo gaussiano congelado de ℓ = 2σ (3
componentes, varianza 1) multiplicado por la misma envolvente A(r)·g(t − r/c), con la
misma amplitud que el pulso suave. Es un patrón que viaja con el pulso sin
deformarse, de modo que tampoco hay decoherencia. σ_b ∈ {0.03, 0.1}, 10
realizaciones. Mide si el primer cruce también da τ_app ∝ T cuando ξ₁ es finito
durante el pulso. **Ni ℓ ni la mezcla se ajustan a la MD.**

## Adenda 2 — 2026-10-15 18:00 −03 (tras la revisión adversarial; no cambia los tests)

- La frase de la adenda 1 «patrón que viaja con el pulso sin deformarse» es
  incorrecta. En B6b el campo fino está congelado en posiciones fijas y lo barre la
  envolvente (revisión O2). El texto de la adenda 1 se deja como se escribió.
- Fuera de esta declaración y marcados EXPLORATORIOS en el informe: los controles de
  B6 (edad real, anchos 5/15), §6.2 (τ_th con la edad de cada umbral) y
  `auxiliar_p2_campo_tardio.py` (respuesta a O1).
