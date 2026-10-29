#!/bin/bash
# Post-proceso de las 4 corridas del pipeline nocturno 2026-10-12:
# medir_eco_fondo (verifica la ventana) y medir_coherencia_frente_estela (xi, tau_th).
# En secuencia; si un paso falla, sigue con el siguiente.
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1
OUT=data/outputs/activo
TMAX=20
for H in 109 10 17 140; do
    D=$OUT/ondas_N79_profunda_h${H}_zfull
    echo ">>> [$(date +%T)] h0=$H eco_fondo"
    nice -n 10 python3 scripts/medir_eco_fondo.py --traj $D/traj.lammpstrj \
        --bounce $D/bounce.dat --out $D/fig_eco_fondo.png --tmax $TMAX > $D/eco_fondo.log 2>&1
    echo "    rc=$?"
    echo ">>> [$(date +%T)] h0=$H coherencia_frente_estela"
    nice -n 10 python3 scripts/medir_coherencia_frente_estela.py --traj $D/traj.lammpstrj \
        --bounce $D/bounce.dat --out $D/fig_coherencia_frente_estela.png --tmax $TMAX > $D/coherencia.log 2>&1
    echo "    rc=$?"
done
echo ">>> TERMINADO $(date +%T)"
