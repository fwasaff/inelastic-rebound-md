# Mapa de rutas — reorganización 2026-10-28

Los informes de auditoría, los informes de arbitraje y las notas de `bitacora/sesiones/`
son registros con fecha y **conservan las rutas antiguas** en su texto. Esta tabla las traduce.

| Ruta anterior | Ruta actual |
|---|---|
| `docs/manuscrito/borrador_rbef_v2.*` | `docs/manuscritos/rbef/` |
| `docs/arbitraje/` | `docs/manuscritos/rbef/arbitraje/` |
| `docs/figuras_rbef/` | `docs/manuscritos/rbef/figuras/` |
| `docs/manuscrito/{einstein_approach, equiparticion_y_virial, onda_vs_calor_fonones}` | `docs/manuscritos/notas_teoricas/` |
| `docs/manuscrito/{comparacion_energias_2012, comparacion_figuras_2012, figuras_2012_original}` | `docs/manuscritos/comparacion_2012/` |
| `docs/manuscrito/historico/` | eliminado (los `.tex` siguen en git, commit `dee1a8e` y anteriores) |
| `docs/research/` | `docs/protocolo/` |
| `docs/estado_del_arte/` | `docs/literatura/` |
| `docs/reunion_gonzalo/` | `docs/reuniones/gonzalo/` |
| `docs/figuras_superficie/` | `resultados/superficie/figuras/` |

Sin cambios: `docs/bitacora/`, `docs/auditoria/`, `lammps/`, `scripts/`, `data/outputs/`.

## Eliminado el 2026-10-28
- `docs/manuscrito/historico/` (4 borradores: rbef, rbf, rbf_en, rebotes_gravedad), con sus PDF.
- Auxiliares de LaTeX (`.aux .log .out .toc`) bajo `docs/`.
- `render_chi.out`, `render_corte.out`, `sweep_velocidades.out` de la raíz (logs de corridas regenerables).
- `video_4canales_solido (Copiar).mp4` (idéntico byte a byte al original).
- Carpetas vacías `python/` y `tests/`.
