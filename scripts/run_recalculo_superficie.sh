#!/usr/bin/env bash
# run_recalculo_superficie.sh — recalcula la particion N=79 con superficie mayor (D-012, Parte B).
# Motivo: B2 mostro que alpha_surf crece con la superficie (8,8,6)->(16,16,10) y a v~2 no converge.
#
#   Etapa 1: (16,16,10) x 6 alturas del sweep (h0 = 11.03 18.64 28.15 41.47 58.6 79.53)
#   Etapa 2: (24,24,14) x 2 alturas (18.64, 79.53): comprueba si alpha_surf converge
#            (~3x los atomos de (16,16,10); la etapa mas pesada)
#
# SIN --go solo LISTA los casos (D-004: ninguna MD nueva sin autorizacion explicita).
#
# Uso: bash scripts/run_recalculo_superficie.sh            # lista y estima, no corre
#      bash scripts/run_recalculo_superficie.sh --go [--jobs 6] [--sin-24]
# Salida: data/outputs/activo/recalculo_superficie/<caso>/{bounce.dat,lammps.log,stderr.log,DONE}
# Idempotente: salta los casos con marca DONE. Mismo input y condiciones que
# run_verificacion_B.sh (dt = 0.005, T_ball = 0, c_ps = 0, bc_xy = p).

set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${ROOT}/data/outputs/activo/recalculo_superficie"
INPUT="${ROOT}/lammps/in.bounce_cluster"
CLUSTER="${ROOT}/lammps/clusters/cluster_N79_min.dat"
TABLE="${ROOT}/data/outputs/terminado/reprod_2012/table_repulsiva.txt"
GO=0; JOBS=6; CON24=1; SOLO24=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --go) GO=1; shift ;;
        --jobs) JOBS="$2"; shift 2 ;;
        --sin-24) CON24=0; shift ;;
        --24-completo) SOLO24=1; shift ;;  # solo (24,24,14) en las 4 alturas que faltan (D-012 paso 1)
        *) echo "Argumento desconocido: $1"; exit 1 ;;
    esac
done

run_case() {
    local name="$1" h0="$2" nx="$3" ny="$4" nz="$5"
    local d="${OUT}/${name}"
    [[ -f "${d}/DONE" ]] && { echo "[skip] ${name}"; return; }
    mkdir -p "${d}"; cp "${TABLE}" "${d}/table_repulsiva.txt"
    local t0=$SECONDS
    ( cd "${d}" && OMP_NUM_THREADS=1 lmp -in "${INPUT}" \
        -var cluster_file "${CLUSTER}" -var h0 "${h0}" \
        -var Nx "${nx}" -var Ny "${ny}" -var Nz "${nz}" \
        -log "${d}/lammps.log" -screen none 2>"${d}/stderr.log" ) \
      && [[ -s "${d}/bounce.dat" ]] \
      && echo "$((SECONDS-t0)) s" > "${d}/DONE" \
      && echo "[ok]   ${name} ($((SECONDS-t0)) s)" \
      || echo "[FALLO] ${name} -> ${d}/stderr.log"
}
export -f run_case; export OUT INPUT CLUSTER TABLE

CASES=()
if [[ ${SOLO24} -eq 1 ]]; then
    for h in 11.03 28.15 41.47 58.6; do CASES+=("S24_h${h} ${h} 24 24 14"); done
else
for h in 11.03 18.64 28.15 41.47 58.6 79.53; do
    CASES+=("S16_h${h} ${h} 16 16 10")
done
fi
if [[ ${CON24} -eq 1 && ${SOLO24} -eq 0 ]]; then
    for h in 18.64 79.53; do CASES+=("S24_h${h} ${h} 24 24 14"); done
fi

echo "Casos (${#CASES[@]}), ${JOBS} en paralelo -> ${OUT}"
echo "Referencia de tiempos (B2, dt=0.005): (16,16,10) ~12 min a h0=79.53; (24,24,14) ~3x atomos => ~40 min"
printf '  %s\n' "${CASES[@]}"
if [[ ${GO} -eq 0 ]]; then
    echo; echo "[dry-run] No se lanzo nada. Repetir con --go tras autorizacion."
    exit 0
fi
mkdir -p "${OUT}"
# los grandes primero para que no queden de cola
printf '%s\n' "${CASES[@]}" | tac | xargs -P "${JOBS}" -I '{}' bash -c 'run_case {}'
echo "FIN $(date)"
