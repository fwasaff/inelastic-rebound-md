#!/bin/bash
# Re-corre medir_coherencia_frente_estela en las 7 alturas guardando C(d) de los
# anillos fijos (C_X). Salida a fig_coherencia_Cd.* (NO pisa fig_coherencia_frente_estela.*).
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1
OUT=data/outputs/activo
for H in 10 17 28.15 56.93 79.03 109 140; do
    D=$OUT/ondas_N79_profunda_h${H}_zfull
    echo ">>> [$(date +%T)] h0=$H"
    nice -n 10 python3 scripts/medir_coherencia_frente_estela.py --traj $D/traj.lammpstrj \
        --bounce $D/bounce.dat --out $D/fig_coherencia_Cd.png --tmax 20 > $D/coherencia_Cd.log 2>&1
    echo "    rc=$?"
done
echo ">>> TERMINADO $(date +%T)"
