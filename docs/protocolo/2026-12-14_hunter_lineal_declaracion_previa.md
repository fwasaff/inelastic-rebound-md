# Declaración previa — base lineal de Hunter para α_surf y criterio de reflexión de Wu

**Escrita:** 2026-12-14 11:16 -03, ANTES de escribir el código y de calcular nada.
**Autorizada por:** Felipe, 2026-12-14 («hazlo»). Post-proceso de corridas existentes, **sin MD
nueva**.
**Origen:** revisión bibliográfica del 2026-12-14
(`docs/literatura/lecturas_frontera_sonido_calor.md`): Hunter 1957 (energía radiada por una
fuerza normal transitoria), Wu, Li & Thornton 2005 (criterio de reflexiones en un sustrato
finito).
**Relación con la pregunta activa:** es el «surrogate lineal» de la presentación de noviembre,
en su versión mínima: una predicción lineal de **cuánta** energía entra a la superficie,
construida con la fuerza de contacto **medida** (incluye el acortamiento de la fuente).
Responde si la entrada de energía a la superficie es lineal. **No responde** si esa energía es
coherente o térmica después (eso sigue siendo b′).

## Transparencia sobre lo ya visto
- α_surf ya visto: (8,8,6) en las 6 alturas (CLAUDE.md y D-012); (16,16,10) en las 6 alturas;
  (12,12,8) y (24,24,14) solo en h0 = 18.64 y 79.53 (D-012 B2 y recálculo).
- **No visto:** α_surf de (24,24,14) en h0 = 11.03, 28.15, 41.47, 58.6 (corridas del
  2026-11-27, nunca analizadas). Son la parte ciega (P3).
- La pendiente ~v^0.9 de α_surf en (16,16,10) se estimó a ojo el 2026-12-14 (1 corrida por
  altura).
- No se ha calculado W_Hunter para ninguna corrida ni se ha medido la duración de contacto por
  corrida (solo τ_c = 2.10 τ FWHM y 3.20 τ al 5 % en una corrida de P1).

## Definiciones (fijadas ahora)
- **Corridas:** N = 79, c_ps = 0, dt = 0.005, T_ball = 0. Losas: (8,8,6) =
  `terminado/cluster_N79/h0_*`; (12,12,8) = `verificacion_B/B2_12x12x8_*`; (16,16,10) =
  `recalculo_superficie/S16_*`; (24,24,14) = `recalculo_superficie/S24_*`.
- **α_surf, E₀, v:** exactamente como en `scripts/analizar_recalculo_superficie.py` (estado en
  el primer máximo de Zcm; z₀ = media de los mínimos; E₀ = N g h₀; v = √(2 g h₀)).
- **Fuerza:** F(t) = M·dVcmz/dt + M·g (balance de momento de la bola, como en P1), con
  np.gradient sobre `bounce.dat` (muestreo 0.1 τ).
- **Ventana del primer contacto:** el bloque contiguo de Uc > 0 que contiene el primer mínimo
  de Zcm, ampliado ±0.5 τ. **T_c** = duración de ese bloque (Uc > 0; la tabla es puramente
  repulsiva, así que Uc es exactamente 0 fuera del contacto).
- **W_Hunter** (Hunter 1957, ec. 20, convención f(ω) = (2π)⁻¹∫f e^{−iωt}dt):
  W = 8β(1+ν)/(ρC₀³)·[(1−ν²)/(1−2ν)]^{1/2}·∫₀^∞ω²|f(ω)|²dω, evaluada en el dominio del tiempo
  con la identidad de Parseval ∫₀^∞ω²|f(ω)|²dω = (4π)⁻¹∫(dF/dt)²dt, y con FFT como control
  (deben coincidir a < 1 %).
- **Medio isótropo equivalente** (D-010: C11 = 97.72, C12 = C44 = 55.63, ρ = 1.075): **Voigt
  (principal)**, que da ν = 1/4 exacto por Cauchy y β = 0.5374. Reuss como banda sistemática:
  ν_R y E_R de Reuss, con el producto β(1+ν)√((1−ν²)/(1−2ν)) = 0.919 (ν = 1/4) interpolado
  linealmente hasta 0.904 (ν = 1/3), según Hutchings 1979.
- **R = α_surf / (W_Hunter/E₀)** por corrida.
- **Criterio de Wu:** N_e = T_c/T₁, T₁ = 2L/c_L, **L = (N_z − 2)·a₀** (las 2 celdas del fondo
  están fijas: `z_fixed_top = 2` en unidades de red), c_L = 9.534 ([001]).
- **Fracción fuera de validez:** fracción de ∫ω²|f|² con ω·a/c_L > 1, con a = radio de contacto
  ≈ 2 σ (fijo), es decir ω > 4.8 τ⁻¹. Se reporta, no se usa para descartar.

## Controles de código (deben pasar antes de mirar R)
- **C1.** Pulso de Hunter f = M₀cos(ω₀t) en |t| ≤ π/2ω₀: el código reproduce su ec. 41,
  W = (1.068)⁵β(1+ν)√((1−ν²)/(1−2ν))/(ρC₀³)·m₁²Z₀⁻³V₀⁵, a < 1 %.
- **C2.** Parseval y FFT coinciden a < 1 % en las corridas reales.
- **C3.** F en caída libre (antes del primer Uc > 0) con |F| < 1 % de F_max.

## Preguntas y reglas de decisión

**P1. ¿La entrada de energía a la superficie sigue la respuesta lineal en función de v?**
Las constantes de calibración (medio isótropo, Hunter vs. Reed) son las mismas a toda v, así
que lo que se compara es la forma, no el nivel. Ajuste por mínimos cuadrados:
log R = a + s·log v, en la losa (24,24,14) (6 alturas), con error estándar de s por mínimos
cuadrados.
- **Lineal** si |s| < 2·SE(s) y |s| < 0.2.
- **Exceso que crece con v (firma no lineal)** si s > 0 y s > 2·SE(s).
- **Déficit que crece con v** si s < 0 y |s| > 2·SE(s).
- Cualquier otro caso: «no determinado».
- Secundario, repetido en (16,16,10) y con solo la bola sólida (v ≤ 1.72, 5 alturas). Si
  primario y secundario discrepan, se reporta la discrepancia y no se elige.
- El nivel (R promedio) se reporta con la banda Voigt–Reuss y el factor de Reed (×4.5) como
  contexto, sin regla.

**P2. ¿El criterio de Wu explica la dependencia de α_surf con el tamaño (D-012 B2)?**
Por altura, déficit relativo D(S) = 1 − α_surf(S)/α_surf(24,24,14) para S = (8,8,6) y
(16,16,10).
- **Apoya** si (i) D(8,8,6) > 0 en las 6 alturas, (ii) la correlación de Spearman entre
  N_e(8,8,6) y D(8,8,6) sobre las 6 alturas es ≥ +0.6 (más reflexiones durante el contacto ⇒
  más déficit), y (iii) N_e(8,8,6) > 1 en al menos 5 de las 6 alturas.
- **No apoya** si falla (i) o si ρ_Spearman ≤ 0.
- Cualquier otro caso: «parcial».

**P3 (ciega). α_surf de (24,24,14) en las 4 alturas no vistas.**
Predicción: Δ = α_surf(24) − α_surf(16) es **> 0 en las 4** y, junto con las 2 alturas ya vistas,
**no crece con v** (Spearman entre v y Δ sobre las 6 alturas ≤ −0.5). Además, |Δ| < 0.02 en las
alturas con N_e(16,16,10) < 1.
- Se cumple / no se cumple, por cláusula. Sin interpretación posterior que la rescate.

## Lo que esto no cubre
- No dice si la energía que entra es coherente o térmica (b′ sigue no determinado).
- Hunter supone semiespacio isótropo, contacto puntual y continuo; las tres cosas son
  aproximadas aquí. Por eso P1 mira la forma en v y no el nivel absoluto.
- Una corrida determinista por punto; B1 mostró que α_surf es el observable más estable frente
  a dt (|Δ| ≤ 0.004).
