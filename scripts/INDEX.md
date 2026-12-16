# scripts/ — índice por función

Los scripts siguen planos porque se importan entre sí (`sys.path` al directorio del script) y
hay unas 100 referencias `scripts/<nombre>` en `.sh` y docstrings. Clasificación por prefijo:

## Simulación (LAMMPS)
| Script | Función |
|---|---|
| `gen_tabla_repulsiva.py` | Tabla LJ puramente repulsiva (c_ps=0) |
| `gen_cluster_init.py` | Geometría FCC inicial de un nanocúmulo |
| `run_reprod.sh` | Reproducción de Gutiérrez 2012, 6 alturas |
| `run_cluster_sweep.sh`, `run_orient_sweep.sh` | Barrido en N, altura y orientación (210 corridas) |
| `run_Nc_dumps.sh` | Corridas cortas con dump por átomo, para medir N_c |
| `run_slab_test.sh` | Convergencia de tamaño de losa (solo orientación o0) |
| `run_ondas_profunda.sh`, `run_ondas_profunda_batch.sh` | Losa profunda (línea B) |
| `run_noche_pipeline.sh`, `run_replicas_pipeline.sh` | Colas nocturnas y réplicas con ruido |

## Análisis — línea A (canales de energía)
`analizar_reprod.py`, `analizar_reprod_fisica.py`, `analizar_cluster_sweep.py`,
`analizar_orient.py` (Tablas 1 y 2 del manuscrito), `analizar_gr.py`, `medir_Nc.py`,
`medir_fusion.py`, `medir_fusion_bola.py`, `verificar_anharmonicidad.py`.

## Análisis — línea B (superficie, τ_th)
| Grupo | Scripts |
|---|---|
| Observables | `medir_coherencia_frente_estela.py`, `medir_eco_fondo.py`, `medir_frente_onda.py`, `medir_polarizacion_frente.py`, `medir_pulso_contacto.py`, `medir_reflexion_borde.py`, `medir_coherencia_radial.py`, `medir_longitud_correlacion.py`, `hunter_lineal.py` (D-013), `analizar_fuerza_fina.py` (D-014), `tabla_articulo_S24.py` (números del borrador v4), `analizar_sweepN_S24.py` (D-015), `analizar_orientaciones_S24.py` (D-016), `analizar_D017.py` (D-017: cara plana, fuerza fina con orientaciones, N_c^ef(N) con orientaciones) |
| Ondas de superficie (k–ω) | `analizar_kw_superficie.py` (K1, D-018), `dispersion_red_superficie_001.py` (dinámica de red de la losa (001), c_R de la red), `explorar_cresta_kw_100.py` (exploratorio: cresta lenta en [100]) |
| Figuras del borrador v4 | `figuras_v4/comun.py` (estilo PRE y lectura), `figuras_v4/fig2_historia.py` … `fig8_estructura.py` → `docs/manuscritos/investigacion/figuras/` |
| Observables retirados | `medir_anisotropia_eta.py` (η), `medir_chi_coherencia.py` (χ) |
| Ajuste de τ_th(v) | `ajustar_tau_th.py` → `_robusto` → `_censurado` → `_7v` → `_7v_int` → `_7v_bloques`; `sensibilidad_tau_th.py` |
| Lotes | `analizar_batch_nuevo.sh`, `analizar_batch_Cd.sh`, `analizar_replicas.sh` |
| Auditoría P1/P2 (2026-10-15) | `auxiliar_p1_*`, `auxiliar_p2_*`, `auxiliar_p2_1_*` (no son parte de la cadena principal) |

## Figuras y video
- **Figuras de la línea B:** `fig_superficie_borrador.py` (usa `estilo_figuras.py`: serif, sin títulos sobre los paneles, ancho = \textwidth del borrador).
- **Figuras:** `fig_*.py`, `gen_sequence_figure.py`, `gen_energy_diagram.py`, `gen_paper_snapshots.py`, `gen_rbf_twocol.py`. Estilo común en `estilo_figuras.py`.
- **Video:** `render_*.py` (OVITO).
- **Lectura de dumps:** `leer_dump.py`.

## Heredados, posiblemente muertos
`run.sh` y `analyze.sh` describen un pipeline `equilibrate → impact → analyze` que dependía del paquete `python/`, borrado
antes. La auditoría (§10, ítem 15) ya lo marcaba. `pyproject.toml` apunta al mismo paquete inexistente.
Pendiente decidir si se eliminan.

## Por revisar
`fig_adhesion.py:27` usa `Path("data/outputs")`, pero los datos están en `data/outputs/terminado/`.
