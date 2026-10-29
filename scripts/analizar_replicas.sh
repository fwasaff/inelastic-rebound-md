#!/bin/bash
# Coherencia (misma configuración que analizar_batch_Cd.sh) sobre las réplicas
# ondas_N79_profunda_h{H}_rep{S}. Uso: bash scripts/analizar_replicas.sh [dir ...]
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1
OUT=data/outputs/activo
DIRS=("$@")
[[ ${#DIRS[@]} -eq 0 ]] && DIRS=($OUT/ondas_N79_profunda_h*_rep*)
for D in "${DIRS[@]}"; do
    [[ -f $D/bounce.dat && -f $D/traj.lammpstrj ]] || { echo "SALTO $D (incompleta)"; continue; }
    echo ">>> [$(date +%T)] $D"
    nice -n 10 python3 scripts/medir_coherencia_frente_estela.py --traj $D/traj.lammpstrj \
        --bounce $D/bounce.dat --out $D/fig_coherencia_Cd.png --tmax 20 > $D/coherencia_Cd.log 2>&1
    echo "    rc=$?"
done
echo ">>> TERMINADO $(date +%T)"
