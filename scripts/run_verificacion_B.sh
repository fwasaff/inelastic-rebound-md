#!/usr/bin/env bash
# run_verificacion_B.sh — Parte B de la verificación numérica (D-012).
# Criterios fijados en docs/protocolo/2026-11-15_verificacion_numerica_declaracion_previa.md
#
#   B1 convergencia en dt:  N=79, dt in {0.01,0.005,0.0025}, h0 in {18.64 (v~0.95), 79.53 (v~2.0)}
#      + réplicas (T_ball=0.01, seeds 1..4) a h0=79.53 (bola fundida: comparación estadística)
#   B2 tamaño de superficie: (8,8,6) ya está en B1; se añaden (12,12,8) y (16,16,10), dt=0.005
#
# Uso: bash scripts/run_verificacion_B.sh [--jobs 6]
# Salida: data/outputs/activo/verificacion_B/<caso>/{bounce.dat,lammps.log,stderr.log}
# Idempotente: salta los casos que ya tienen la marca DONE.

set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${ROOT}/data/outputs/activo/verificacion_B"
INPUT="${ROOT}/lammps/in.bounce_cluster"
CLUSTER="${ROOT}/lammps/clusters/cluster_N79_min.dat"
TABLE="${ROOT}/data/outputs/terminado/reprod_2012/table_repulsiva.txt"
JOBS=6
[[ "${1:-}" == "--jobs" ]] && JOBS="$2"
mkdir -p "${OUT}"

run_case() {
    # nombre dt h0 Nx Ny Nz T_ball seed
    local name="$1" dt="$2" h0="$3" nx="$4" ny="$5" nz="$6" tb="$7" seed="$8"
    local d="${OUT}/${name}"
    [[ -f "${d}/DONE" ]] && { echo "[skip] ${name}"; return; }
    mkdir -p "${d}"; cp "${TABLE}" "${d}/table_repulsiva.txt"
    local t0=$SECONDS
    ( cd "${d}" && OMP_NUM_THREADS=1 lmp -in "${INPUT}" \
        -var cluster_file "${CLUSTER}" -var h0 "${h0}" -var dt "${dt}" \
        -var Nx "${nx}" -var Ny "${ny}" -var Nz "${nz}" \
        -var T_ball "${tb}" -var seed "${seed}" \
        -log "${d}/lammps.log" -screen none 2>"${d}/stderr.log" ) \
      && [[ -s "${d}/bounce.dat" ]] \
      && echo "$((SECONDS-t0)) s" > "${d}/DONE" \
      && echo "[ok]   ${name} ($((SECONDS-t0)) s)" \
      || echo "[FALLO] ${name} -> ${d}/stderr.log"
}
export -f run_case; export OUT INPUT CLUSTER TABLE

CASES=()
for h in 18.64 79.53; do
  for dt in 0.01 0.005 0.0025; do
    CASES+=("B1_det_h${h}_dt${dt} ${dt} ${h} 8 8 6 0.0 12345")
  done
done
for s in 1 2 3 4; do
  for dt in 0.01 0.005 0.0025; do
    CASES+=("B1_rep_h79.53_s${s}_dt${dt} ${dt} 79.53 8 8 6 0.01 ${s}")
  done
done
for h in 18.64 79.53; do
  CASES+=("B2_12x12x8_h${h} 0.005 ${h} 12 12 8 0.0 12345")
  CASES+=("B2_16x16x10_h${h} 0.005 ${h} 16 16 10 0.0 12345")
done

echo "${#CASES[@]} casos, ${JOBS} en paralelo -> ${OUT}"
# los grandes primero para que no queden de cola
printf '%s\n' "${CASES[@]}" | tac | xargs -P "${JOBS}" -I '{}' bash -c 'run_case {}'
echo "FIN $(date)"
