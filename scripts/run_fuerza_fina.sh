#!/usr/bin/env bash
# run_fuerza_fina.sh — (24,24,14) x 6 alturas con fuerza de contacto directa cada paso (D-014).
# Declaracion: docs/protocolo/2026-12-14_fuerza_fina_declaracion_previa.md
# SIN --go solo lista (D-004). Idempotente (marca DONE).
# Uso: bash scripts/run_fuerza_fina.sh [--go] [--jobs 6]
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${ROOT}/data/outputs/activo/fuerza_fina"
INPUT="${ROOT}/lammps/in.bounce_cluster"
CLUSTER="${ROOT}/lammps/clusters/cluster_N79_min.dat"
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
    local name="$1" h0="$2" t0="$3" t1="$4"
    local d="${OUT}/${name}"
    [[ -f "${d}/DONE" ]] && { echo "[skip] ${name}"; return; }
    mkdir -p "${d}"; cp "${TABLE}" "${d}/table_repulsiva.txt"
    local s=$SECONDS
    ( cd "${d}" && OMP_NUM_THREADS=1 lmp -in "${INPUT}" \
        -var cluster_file "${CLUSTER}" -var h0 "${h0}" \
        -var Nx 24 -var Ny 24 -var Nz 14 \
        -var ffine_t0 "${t0}" -var ffine_t1 "${t1}" \
        -log "${d}/lammps.log" -screen none 2>"${d}/stderr.log" ) \
      && [[ -s "${d}/fuerza_fina.dat" ]] \
      && echo "$((SECONDS-s)) s" > "${d}/DONE" \
      && echo "[ok]   ${name} ($((SECONDS-s)) s) $(date +%T)" \
      || echo "[FALLO] ${name} -> ${d}/stderr.log"
}
export -f run_case; export OUT INPUT CLUSTER TABLE
CASES=("S24f_h11.03 11.03 20 34" "S24f_h18.64 18.64 30 45" "S24f_h28.15 28.15 40 54"
       "S24f_h41.47 41.47 50 63" "S24f_h58.6 58.6 61 74" "S24f_h79.53 79.53 73 85")
echo "Casos (${#CASES[@]}), ${JOBS} en paralelo -> ${OUT}  (ref: S24 ~35 min c/u en serie de 1 hilo)"
printf '  %s\n' "${CASES[@]}"
[[ ${GO} -eq 0 ]] && { echo "[dry-run] Repetir con --go."; exit 0; }
mkdir -p "${OUT}"
printf '%s\n' "${CASES[@]}" | xargs -P "${JOBS}" -I '{}' bash -c 'run_case {}'
echo "FIN $(date)"
