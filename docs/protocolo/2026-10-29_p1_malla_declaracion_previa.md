# Declaración previa — malla de definiciones para b′ (P1, objeción 17)

**Escrita:** 2026-10-29 01:00 -03, ANTES de calcular ninguna celda de la malla con el código nuevo.
**Origen:** revisión adversarial de P1 del 2026-10-29 (objeciones 17 y 19).

## Transparencia sobre lo ya visto
El revisor calculó una versión **aproximada** de esta malla con números tipeados a mano
(τ_th de los logs de P2, sin recalcular σ por variante en u = 0.20). Vio celdas desde
−3.4σ hasta +3–4σ y la producción en +0.041 (1.2σ). Esta declaración **no es ciega** a
ese rango. Lo que se fija ahora es el criterio, para que la versión formal no se lea
después de ver su resultado.

## Qué se calcula
Para cada combinación se ajusta  ln(τ_th/τ_c) = c − b′·ln ε,  ε = v², por mínimos
cuadrados ponderados con σ = σ_τ/τ_th (σ_τ de bootstrap Tobit, **200** réplicas, semilla
20261029). La σ de b′ se multiplica por el factor de Birge √max(1, χ²/gl).

**Definiciones de τ_c** (todas sobre F_rec = M·dV/dt + M·g, ventana W con F > 1 % del
máximo, como en D-003):
1. τ_eff = (∫F)² / ∫F²  (principal de P1)
2. J/F_max
3. |W|, longitud de la ventana
4. rms_F: ancho rms temporal respecto del centroide, ponderado por F
5. τ_spec = √(∫F² / ∫Ḟ²)

FWHM(F) y FWHM(Uc) **no entran en el criterio**: la fuerza tiene submáximos al 75–95 %
del máximo y esas medidas dependen de cuál gane el argmax (objeción 20). Se reportan
aparte, sin voto.

**Definiciones de τ_th** (observable ξ de producción, variante V0, dmax 15σ, edad ≤ 6τ,
mismos frames y filtros que P2):
- estimador: primer cruce (Tobit) e integral (piso = mediana de ξ con edad ≥ 4τ)
- umbral u del frente para la edad: 0.10, 0.15, 0.20 (recta propia de cada u)
- ancho del anillo: 10σ y 15σ

12 conjuntos de τ_th × 5 τ_c = **60 celdas** en el subconjunto principal (7 alturas).
El subconjunto de bola sólida {10, 17, 28.15, 56.93} se calcula igual y se rotula
**EXPLORATORIO** (D-003 §7); no entra en el criterio.

## Control de implementación (condición para seguir)
La celda (primer cruce, u = 0.15, ancho 10, τ_eff) debe reproducir el valor de
`data/outputs/activo/p2_observables/analisis_real.log` (b′ = +0.041) con diferencia
< 0.01. Si no, se detiene el análisis y se corrige el código antes de leer nada más.
Una celda con algún τ_th no convergente se descarta y se cuenta; si se descarta más del
20 % de la malla, el resultado se marca **no evaluable**.

## Regla de lectura (simétrica; reemplaza la regla 6 de D-003 para esta malla)
Sobre las 60 celdas, con z = b′/σ_Birge:
- **max |z| < 2** → «b′ compatible con 0 bajo todas las definiciones declaradas».
- **algún |z| ≥ 3, en cualquier signo** → P1 se reclasifica como **«b′ no determinado»**.
- **en medio** (max |z| entre 2 y 3) → **no concluyente**.

Siempre se reportan: el rango de b′ entre celdas, su desviación estándar entre celdas
frente a la σ media (sistemático frente a estadístico), y la fracción de celdas con
|z| ≥ 2 en cada signo.

## Lo que esta malla no puede decidir
- No dice si hay anarmonicidad: con un solo barrido en v, τ_c y ε varían juntos (D-003 §9).
- No cubre la elección de ξ como observable (P2) ni la edad medida con otro detector.
- Sin réplicas independientes (C.7); las σ vienen de bootstrap sobre una trayectoria.
- No lanza MD (D-004).
