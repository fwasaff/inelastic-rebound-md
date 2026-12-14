#!/usr/bin/env bash
# run_orientaciones_S24.sh — 20 orientaciones de la bola N=79 x 6 alturas, losa 24x24x14 (D-016).
# Declaracion previa: docs/protocolo/2026-12-14_orientaciones_S24_declaracion_previa.md
# Orientaciones: lammps/clusters/orientaciones_D016.txt (casos O{kk}_h{h0}).
#
# SIN --go solo LISTA los casos (D-004: ninguna MD nueva sin autorizacion explicita).
# Uso: bash scripts/run_orientaciones_S24.sh [--go] [--jobs 6]
# Salida: data/outputs/activo/sweepN_S24/<caso>/{bounce.dat,lammps.log,stderr.log,DONE}
# Idempotente: salta los casos con marca DONE.

set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${ROOT}/data/outputs/activo/orientaciones_S24"
ORI="${ROOT}/lammps/clusters/orientaciones_D016.txt"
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
    local name="$1" h0="$2" ax="$3" ay="$4" az="$5"
    local d="${OUT}/${name}"
    [[ -f "${d}/DONE" ]] && { echo "[skip] ${name}"; return; }
    mkdir -p "${d}"; cp "${TABLE}" "${d}/table_repulsiva.txt"
    local t0=$SECONDS
    ( cd "${d}" && OMP_NUM_THREADS=1 lmp -in "${INPUT}" \
        -var cluster_file "${CLDIR}/cluster_N79_min.dat" -var h0 "${h0}" \
        -var Nx 24 -var Ny 24 -var Nz 14 -var ax "${ax}" -var ay "${ay}" -var az "${az}" \
        -log "${d}/lammps.log" -screen none 2>"${d}/stderr.log" ) \
      && [[ -s "${d}/bounce.dat" ]] \
      && echo "$((SECONDS-t0)) s" > "${d}/DONE" \
      && echo "[ok]   ${name} ($((SECONDS-t0)) s) $(date +%H:%M:%S)" \
      || echo "[FALLO] ${name} -> ${d}/stderr.log"
}
export -f run_case; export OUT INPUT CLDIR TABLE

CASES=()
while read -r k ax ay az; do
    [[ "${k}" == \#* ]] && continue
    for h in 79.53 58.6 41.47 28.15 18.64 11.03; do CASES+=("O${k}_h${h} ${h} ${ax} ${ay} ${az}"); done
done < "${ORI}"

echo "Casos (${#CASES[@]}), ${JOBS} en paralelo -> ${OUT}  (ref: S24 ~36 min c/u con 1 hilo)"
printf '  %s\n' "${CASES[@]}"
if [[ ${GO} -eq 0 ]]; then
    echo; echo "[dry-run] No se lanzo nada. Repetir con --go tras autorizacion."
    exit 0
fi
mkdir -p "${OUT}"
printf '%s\n' "${CASES[@]}" | xargs -P "${JOBS}" -I '{}' bash -c 'run_case {}'
echo "FIN $(date)"
