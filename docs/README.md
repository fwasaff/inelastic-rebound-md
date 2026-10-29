# docs/ — mapa de la investigación

Para volver al proyecto después de una pausa o de una reunión, leer en este orden:

1. `bitacora/00_pregunta_activa.md` — la UNA pregunta vigente, su estado y lo que NO hay que hacer.
2. `../resultados/README.md` — qué está medido, con qué script, de qué corrida, y con qué estado.
3. `auditoria/2026-10-15_matriz_resultados.md` — qué se sostiene y qué no, según la auditoría.
4. `bitacora/sesiones/` — el diario, por fecha, solo si hace falta el detalle.

## Dos líneas de trabajo

| Línea | Pregunta | Estado | Dónde |
|---|---|---|---|
| **A. Canales de energía** | Un impacto con energía E₀ ¿cómo se reparte entre CM, modos internos y fonones? | Manuscrito RBEF, pendiente de ronda 3 | `manuscritos/rbef/` |
| **B. Superficie: onda o calor** | ¿La energía que entra a la superficie es sonido coherente o calor? (mandato de Gonzalo, H1: τ_th baja con v) | Activa | `bitacora/`, `protocolo/`, `auditoria/` |

## Carpetas

| Carpeta | Contenido | Se actualiza |
|---|---|---|
| `bitacora/` | Pregunta activa, diario por sesión, ideas aparcadas, guía de conceptos | Cada sesión |
| `protocolo/` | Metodología: declaraciones previas (escritas ANTES de correr), `decisions.md`, `evidence_matrix.md`, `roadmap.md` | Antes de cada análisis nuevo |
| `auditoria/` | Revisiones independientes con fecha, y la matriz de resultados | Por auditoría |
| `literatura/` | Estado del arte (`estado_del_arte.html`) | Al hacer una búsqueda |
| `manuscritos/rbef/` | `borrador_rbef_v2.tex` (activo), `figuras/`, `arbitraje/` | Por ronda |
| `manuscritos/superficie/` | `borrador_superficie_v0.tex` (línea B: τ_th, resultado negativo y protocolo; **borrador de trabajo**), `figuras/` | Por versión |
| `manuscritos/notas_teoricas/` | Notas técnicas: Einstein, equipartición y virial, onda vs calor | Rara vez |
| `manuscritos/comparacion_2012/` | Comparación con Gutiérrez et al. 2012 y sus figuras originales | Cerrado |
| `reuniones/gonzalo/` | Presentaciones, guiones, videos y figuras de reunión | Por reunión |

## Ciclo de trabajo (metodología)

```
pregunta (bitacora/00_pregunta_activa.md)
   → declaración previa: modelo, test y regla de decisión, ANTES de ver datos (protocolo/)
   → corrida (lammps/ + scripts/run_*.sh)  → data/outputs/activo/<corrida>/
   → análisis (scripts/medir_*, ajustar_*)  → logs y figuras en data/outputs/activo/
   → revisión adversarial / auditoría (auditoria/)
   → registro del resultado y su estado (resultados/README.md)
   → bitácora de la sesión (bitacora/sesiones/)
   → manuscrito, solo con resultados en estado CONFIRMADO
```

Reglas que ya se aplican en este proyecto:
- Un análisis exploratorio, o elegido tras ver los datos, se rotula **EXPLORATORIO** y no reemplaza al declarado.
- Todo resultado lleva su estado: CONFIRMADO, PROVISIONAL, NO SOSTENIDO o NO DEMOSTRADO.
- Un número publicado debe poder rastrearse hasta una corrida y un script.
- Las bitácoras y los informes de auditoría con fecha son registros: no se reescriben.

Equivalencias con las rutas anteriores a la reorganización: `MAPA_RUTAS.md`.
