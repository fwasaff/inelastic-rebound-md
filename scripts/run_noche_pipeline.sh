#!/bin/bash
# ==============================================================================
# run_noche_pipeline.sh
# Cola de corridas profundas para dejar toda la noche. Ver la "Declaración
# previa" en docs/bitacora/00_pregunta_activa.md (2026-10-11): los puntos y el
# modelo están fijados ANTES de correr.
#
# Orden por prioridad (no por altura): si el tiempo no alcanza se cae el último.
#   1. h0=109  v~2.3   punto de alta v del plan (potencia 73% -> 98%)
#   2. h0=10   v~0.6   baja v: brazo de palanca + base cuasi-armónica (Lamb)
#   3. h0=17   v~0.9   baja v
#   4. h0=140  v~2.6   alta v, la más larga y la más expuesta a la objeción 16
#
# Guarda: antes de lanzar una corrida se estima su duración (medida: 2.63
# pasos/s + ~22 min de preparación) y se SALTA si no termina antes de DEADLINE.
# Las corridas ya hechas no se ven afectadas.
#
# Uso (la laptop no debe suspenderse):
#   systemd-inhibit --what=idle:sleep:handle-lid-switch --why="LAMMPS noche" \
#       nohup bash scripts/run_noche_pipeline.sh --deadline "tomorrow 09:30" \
#       > data/outputs/activo/pipeline_noche.log 2>&1 &
#
# Si una corrida falla, el pipeline sigue con la siguiente (queda anotado).
# Determinista: alturas NUEVAS siempre, nunca repetir una ya corrida.
# ==============================================================================

set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$SCRIPT_DIR")"
OUT="$ROOT_DIR/data/outputs/activo"

DEADLINE_STR="tomorrow 09:30"
ALTURAS=(109 10 17 140)
MARGEN=20
SUFIJO="_zfull"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --deadline) DEADLINE_STR="$2"; shift 2 ;;
        --alturas)  read -r -a ALTURAS <<< "$2"; shift 2 ;;
        --margen)   MARGEN="$2"; shift 2 ;;
        *) echo "Opción desconocida: $1"; exit 1 ;;
    esac
done

DEADLINE=$(date -d "$DEADLINE_STR" +%s)
echo "=============================================================="
echo " PIPELINE NOCHE  inicio: $(date '+%F %T')"
echo " deadline: $(date -d @"$DEADLINE" '+%F %T')   alturas: ${ALTURAS[*]}"
echo "=============================================================="

for H0 in "${ALTURAS[@]}"; do
    NOMBRE="ondas_N79_profunda_h${H0}${SUFIJO}"
    EST=$(python3 -c "
h=$H0; m=$MARGEN
t=(2*(h-1.73)/0.026)**0.5 + m
print(int(t/0.005/2.63 + 22*60))")
    AHORA=$(date +%s)
    if (( AHORA + EST > DEADLINE )); then
        echo ">>> [$(date +%T)] SALTO h0=$H0: estimado $((EST/60)) min, termina $(date -d @$((AHORA+EST)) +%T) > deadline"
        continue
    fi
    if [[ -f "$OUT/$NOMBRE/bounce.dat" ]]; then
        echo ">>> [$(date +%T)] SALTO h0=$H0: ya existe $NOMBRE"
        continue
    fi
    echo ">>> [$(date +%T)] Lanzando h0=$H0 (estimado $((EST/60)) min)"
    t0=$(date +%s)
    bash "$SCRIPT_DIR/run_ondas_profunda.sh" --h0 "$H0" --margen "$MARGEN" \
         --nombre "$NOMBRE" --fg
    RC=$?
    t1=$(date +%s)
    echo ">>> [$(date +%T)] Terminó h0=$H0 rc=$RC en $(( (t1-t0)/60 )) min"
    if [[ $RC -ne 0 ]]; then
        echo "!!! FALLÓ h0=$H0 (rc=$RC); sigo con la siguiente"
        tail -5 "$OUT/$NOMBRE/lammps.log" 2>/dev/null
        continue
    fi
    # Chequeo barato (sin leer el dump): velocidad real de impacto y tamaño.
    python3 - "$OUT/$NOMBRE/bounce.dat" <<'EOF'
import sys, numpy as np
d = np.loadtxt(sys.argv[1], comments="#")
print(f"    v_imp medida = {abs(d[:,2].min()):.3f} sigma/tau  (max|Vcmz| antes del contacto)")
EOF
    du -sh "$OUT/$NOMBRE" | sed 's/^/    tamaño: /'
done

echo "=============================================================="
echo " PIPELINE TERMINADO: $(date '+%F %T')"
echo "=============================================================="
echo "Por la mañana, para cada corrida:"
echo "  python3 scripts/medir_eco_fondo.py --traj <dir>/traj.lammpstrj --bounce <dir>/bounce.dat --out <dir>/fig_eco_fondo.png --tmax $MARGEN"
echo "  python3 scripts/medir_coherencia_frente_estela.py --traj ... --bounce ... --out ..."
echo "  python3 scripts/medir_fusion.py   (objeción 16, en las de alta v)"
