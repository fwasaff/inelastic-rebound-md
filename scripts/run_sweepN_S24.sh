#!/usr/bin/env bash
# run_sweepN_S24.sh — sweep N y dumps de la bola con la losa 24x24x14 (D-015).
# Declaracion previa: docs/protocolo/2026-12-14_sweepN_S24_declaracion_previa.md
#
#   A: N in {13,55,87} x 6 alturas                 (casos N{N}_h{h0})
#   B: N=79 x 6 alturas con dump solo de la bola    (casos D79_h{h0}; dump cada 0.25 tau)
#
# SIN --go solo LISTA los casos (D-004: ninguna MD nueva sin autorizacion explicita).
# Uso: bash scripts/run_sweepN_S24.sh [--go] [--jobs 6]
# Salida: data/outputs/activo/sweepN_S24/<caso>/{bounce.dat,lammps.log,stderr.log,[traj.lammpstrj],DONE}
# Idempotente: salta los casos con marca DONE.

set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${ROOT}/data/outputs/activo/sweepN_S24"
INPUT="${ROOT}/lammps/in.bounce_cluster"
CLDIR="${ROOT}/lammps/clusters"
TABLE="${ROOT}/data/outputs/terminado/reprod_2012/table_repulsiva.txt"
GO=0; JOBS=6
while [[ $# -gt 0 ]]; do
    case "$1" in
        --go) GO=1; shift ;;
        --jobs) JOBS="$2"; shift 2 ;;
        *) echo "Argumento desconocido: $1"; exit 1 ;;
    esac
done

run_case() {
    local name="$1" n="$2" h0="$3" dumpf="$4"
    local d="${OUT}/${name}"
    [[ -f "${d}/DONE" ]] && { echo "[skip] ${name}"; return; }
    mkdir -p "${d}"; cp "${TABLE}" "${d}/table_repulsiva.txt"
    local extra=()
    if [[ "${dumpf}" -gt 0 ]]; then extra=(-var dump_freq "${dumpf}" -var z_dump_bot 25); fi
    local t0=$SECONDS
    ( cd "${d}" && OMP_NUM_THREADS=1 lmp -in "${INPUT}" \
        -var cluster_file "${CLDIR}/cluster_N${n}_min.dat" -var h0 "${h0}" \
        -var Nx 24 -var Ny 24 -var Nz 14 "${extra[@]}" \
        -log "${d}/lammps.log" -screen none 2>"${d}/stderr.log" ) \
      && [[ -s "${d}/bounce.dat" ]] \
      && { [[ "${dumpf}" -eq 0 ]] || [[ -s "${d}/traj.lammpstrj" ]]; } \
      && echo "$((SECONDS-t0)) s" > "${d}/DONE" \
      && echo "[ok]   ${name} ($((SECONDS-t0)) s) $(date +%H:%M:%S)" \
      || echo "[FALLO] ${name} -> ${d}/stderr.log"
}
export -f run_case; export OUT INPUT CLDIR TABLE

CASES=()
for n in 87 55 13; do
    for h in 79.53 58.6 41.47 28.15 18.64 11.03; do CASES+=("N${n}_h${h} ${n} ${h} 0"); done
done
for h in 79.53 58.6 41.47 28.15 18.64 11.03; do CASES+=("D79_h${h} 79 ${h} 50"); done

echo "Casos (${#CASES[@]}), ${JOBS} en paralelo -> ${OUT}  (ref: S24 ~36 min c/u con 1 hilo)"
printf '  %s\n' "${CASES[@]}"
if [[ ${GO} -eq 0 ]]; then
    echo; echo "[dry-run] No se lanzo nada. Repetir con --go tras autorizacion."
    exit 0
fi
mkdir -p "${OUT}"
printf '%s\n' "${CASES[@]}" | xargs -P "${JOBS}" -I '{}' bash -c 'run_case {}'
echo "FIN $(date)"
