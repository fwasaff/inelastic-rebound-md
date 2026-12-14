#!/bin/bash
# ==============================================================================
# run_replicas_pipeline.sh
# Réplicas independientes (punto C.7 del plan, bitácora 2026-10-13): misma altura,
# ruido térmico inicial en la BOLA (T_ball) con semilla distinta. La superficie
# queda fría para no contaminar C_amp(d). Ver "Declaración previa de réplicas".
#
# Cola interleaved "altura:semilla" (si no alcanza el tiempo, cae la última):
#   10:1 17:1 10:2 17:2 10:3 17:3
# Directorios: ondas_N79_profunda_h{H}_rep{SEMILLA}   (las _zfull sin ruido NO se tocan)
#
# Guarda: se SALTA una corrida si no termina antes de DEADLINE (estimado con
# 2.63 pasos/s + 22 min de preparación, igual que run_noche_pipeline.sh).
#
# Uso (la laptop no debe suspenderse):
#   systemd-inhibit --what=idle:sleep:handle-lid-switch --why="LAMMPS replicas" \
#       nohup bash scripts/run_replicas_pipeline.sh --deadline "tomorrow 09:30" \
#       > data/outputs/activo/pipeline_replicas.log 2>&1 &
# ==============================================================================
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$SCRIPT_DIR")"
OUT="$ROOT_DIR/data/outputs/activo"

DEADLINE_STR="tomorrow 09:30"
COLA=(10:1 17:1 10:2 17:2 10:3 17:3)
MARGEN=20
T_BALL=0.002

while [[ $# -gt 0 ]]; do
    case "$1" in
        --deadline) DEADLINE_STR="$2"; shift 2 ;;
        --cola)     read -r -a COLA <<< "$2"; shift 2 ;;
        --t-ball)   T_BALL="$2"; shift 2 ;;
        --margen)   MARGEN="$2"; shift 2 ;;
        *) echo "Opción desconocida: $1"; exit 1 ;;
    esac
done

DEADLINE=$(date -d "$DEADLINE_STR" +%s)
echo "=============================================================="
echo " PIPELINE RÉPLICAS  inicio: $(date '+%F %T')   T_ball=$T_BALL"
echo " deadline: $(date -d @"$DEADLINE" '+%F %T')   cola: ${COLA[*]}"
echo "=============================================================="

for ITEM in "${COLA[@]}"; do
    H0="${ITEM%%:*}"; SEMILLA="${ITEM##*:}"
    NOMBRE="ondas_N79_profunda_h${H0}_rep${SEMILLA}"
    EST=$(python3 -c "
h=$H0; m=$MARGEN
t=(2*(h-1.73)/0.026)**0.5 + m
print(int(t/0.005/2.63 + 22*60))")
    AHORA=$(date +%s)
    if (( AHORA + EST > DEADLINE )); then
        echo ">>> [$(date +%T)] SALTO $ITEM: estimado $((EST/60)) min, termina $(date -d @$((AHORA+EST)) +%T) > deadline"
        continue
    fi
    if [[ -f "$OUT/$NOMBRE/bounce.dat" ]]; then
        echo ">>> [$(date +%T)] SALTO $ITEM: ya existe $NOMBRE"
        continue
    fi
    echo ">>> [$(date +%T)] Lanzando h0=$H0 semilla=$SEMILLA (estimado $((EST/60)) min)"
    t0=$(date +%s)
    bash "$SCRIPT_DIR/run_ondas_profunda.sh" --h0 "$H0" --margen "$MARGEN" \
         --t-ball "$T_BALL" --seed "$SEMILLA" --nombre "$NOMBRE" --fg
    RC=$?
    t1=$(date +%s)
    echo ">>> [$(date +%T)] Terminó $ITEM rc=$RC en $(( (t1-t0)/60 )) min"
    if [[ $RC -ne 0 ]]; then
        echo "!!! FALLÓ $ITEM (rc=$RC); sigo con la siguiente"
        tail -5 "$OUT/$NOMBRE/lammps.log" 2>/dev/null
        continue
    fi
    python3 - "$OUT/$NOMBRE/bounce.dat" <<'PY'
import sys, numpy as np
d = np.loadtxt(sys.argv[1], comments="#")
print(f"    v_imp medida = {abs(d[:,2].min()):.3f} sigma/tau")
PY
    du -sh "$OUT/$NOMBRE" | sed 's/^/    tamaño: /'
done
echo "=============================================================="
echo " PIPELINE RÉPLICAS TERMINADO: $(date '+%F %T')"
echo "=============================================================="
