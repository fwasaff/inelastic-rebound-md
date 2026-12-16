# Videos para las reuniones con Gonzalo

Los `.mp4` no se versionan (`*.mp4` está en `.gitignore`); este índice sí. Cada video se
regenera con el script indicado (OVITO: `LD_LIBRARY_PATH=~/ovito_env/lib/python3.12/site-packages/PySide6/Qt/lib ~/ovito_env/bin/python scripts/...`).

| Carpeta | Estado | Qué muestra |
|---|---|---|
| `03_lineaB_onda_calor_2026-12/` | **vigente** | Línea B: ¿la energía que deja el impacto en la superficie viaja como onda o queda como calor? |
| `01_canales_energia_2026-07/` | histórico | Los cuatro canales de energía (α_CM, α_TB, α_VB, α_surf) en vivo, losa 8×8×6 |
| `02_ondas_superficie_2026-07/` | histórico | Primeras vistas de las ondas en la superficie (KE por átomo, anisotropía η) |

---

## 03 — Línea B: onda o calor (2026-12-15)

Losa profunda 80×80×40 (bordes laterales libres, 5 capas fijas abajo), N = 79, orientación
canónica. Corridas `data/outputs/activo/ondas_N79_profunda_{h10,h140}_zfull`. Script:
`scripts/render_lineaB_ovito.py --run hXX --vista {cenital,corte}`; el corte usa
`corte_y.npz` de `scripts/extraer_corte_lineaB.py`.

**Color = v_z con signo** (azul baja, rojo sube, blanco quieto). Una onda coherente se ve como
bandas anchas y suaves; el calor sería un moteado átomo a átomo. La escala es distinta en cada
video (percentil 99.5 de |v_z| a +6 τ): se comparan formas, no amplitudes. Reloj: t − t_pico,
con t_pico el máximo de la energía de contacto U_c. Unos 11 s a 8 cuadros/s, de −2 a +20 τ:
conviene verlos en bucle o a media velocidad.

| Archivo | Contenido |
|---|---|
| `cenital_h10_vs_h140.mp4` | **Para mostrar.** Capa superior vista desde arriba, h10 (v = 0.55) a la izquierda y h140 (v = 2.66) a la derecha, sincronizados. Curva negra: frente de Rayleigh lineal de la red, c_R(θ)·Δt |
| `corte_h10_vs_h140.mp4` | **Para mostrar.** Corte vertical de 3 σ por el punto de impacto, h10 arriba y h140 abajo. Arcos: c_L·Δt (azul) y c_T·Δt (naranja); marcas verdes: c_R·Δt en la superficie |
| `cenital_h10.mp4`, `cenital_h140.mp4` | Las vistas cenitales por separado (1000×1000) |
| `corte_h10.mp4`, `corte_h140.mp4` | Los cortes por separado (1400×840) |
| `cuadros/*.png` | Un cuadro fijo de cada uno (cenital a +9 τ, corte a +4.6 τ), para diapositivas |

Qué mirar:
- **Cenital:** el anillo de Rayleigh sale anisótropo y va pegado a la curva negra; hacia +10 τ
  llega a los bordes libres y lo que sigue es reflexión. A v alta aparecen paquetes cortos en las
  diagonales [110] y una cruz moteada en [100] cerca del centro.
- **Corte:** los frentes L y T bajan sobre sus arcos; hacia +6–7 τ el L llega al fondo fijo y
  vuelve (eco). En h10 todo son bandas; en h140 hay un moteado dentro del cono bajo el impacto y
  la bola sale aplastada, pero fuera del arco c_T el campo sigue en bandas.
- Lectura cuantitativa: K1 (D-018) y K2 (D-019) en `docs/protocolo/decisions.md`; K2 da que el
  contenido de alta frecuencia lo fija el contacto y no se redistribuye en los ~15 τ siguientes.

## 01 — Canales de energía (2026-07)

Losa 8×8×6 (α_surf sesgado 28–47 % bajo, D-012/D-013): sirven como ilustración de los canales,
no por sus números.

| Archivo | Script | Contenido |
|---|---|---|
| `canal_alpha_cm.mp4`, `canal_alpha_TB.mp4`, `canal_alpha_VB.mp4`, `canal_alpha_surf.mp4` | `render_video_canal.py` | Un video por canal, con su ecuación y su % de E₀ en vivo |
| `video_4canales_solido.mp4` | `render_video_4canales.py` | Los cuatro canales en una grilla 2×2 sincronizada |
| `video_N79_v1.16_solido_canales.mp4` | `render_video_canales.py` | Dos paneles: KE por átomo y PE relativa por átomo, v = 1.16 (bola sólida) |
| `video_N79_v2.0_fusion_canales.mp4` | `render_video_canales.py` | Lo mismo a v = 2.0 (bola caliente); lo citan `presentacion_gonzalo.tex` |

## 02 — Ondas en la superficie (2026-07)

Superados por los videos de 03 (v_z con signo en la losa profunda distingue onda de calor; la KE
no).

| Archivo | Script | Contenido |
|---|---|---|
| `ondas_superficie_grande.mp4` | `render_video_ondas.py` | Vista cenital por KE por átomo, losa 40×40 periódica: el frente balístico hasta que choca con su propia imagen |
| `ondas_superficie_libre.mp4`, `ondas_superficie_esponja_test.mp4` | `render_video_ondas.py` | Lo mismo con bordes libres y con esponja absorbente (prueba) |
| `eta_superficie.mp4` | `render_video_eta.py` | Anisotropía local de velocidades η(r, t): rojo coherente, azul isótropo |
