#!/usr/bin/env bash
# run_D017.sh — D-017: (A) cara plana, 20 orientaciones nuevas en h0=41.47; (B) fuerza fina en
# O11, O20, O09 x 6 alturas; (C) N in {13,55,87} x O01-O10 x 4 alturas. Losa 24x24x14.
# Declaracion previa: docs/protocolo/2026-12-15_D017_declaracion_previa.md
# SIN --go solo LISTA los casos (D-004). Idempotente (marca DONE). Orden A -> B -> C.
# Uso: bash scripts/run_D017.sh [--go] [--jobs 6]
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${ROOT}/data/outputs/activo/D017"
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

# caso: nombre N h0 ax ay az t0 t1   (t0 < 0: sin fuerza fina)
run_case() {
    local name="$1" n="$2" h0="$3" ax="$4" ay="$5" az="$6" t0="$7" t1="$8"
    local d="${OUT}/${name}"
    [[ -f "${d}/DONE" ]] && { echo "[skip] ${name}"; return; }
    mkdir -p "${d}"; cp "${TABLE}" "${d}/table_repulsiva.txt"
    local s=$SECONDS
    ( cd "${d}" && OMP_NUM_THREADS=1 lmp -in "${INPUT}" \
        -var cluster_file "${CLDIR}/cluster_N${n}_min.dat" -var h0 "${h0}" \
        -var Nx 24 -var Ny 24 -var Nz 14 -var ax "${ax}" -var ay "${ay}" -var az "${az}" \
        -var ffine_t0 "${t0}" -var ffine_t1 "${t1}" \
        -log "${d}/lammps.log" -screen none 2>"${d}/stderr.log" ) \
      && [[ -s "${d}/bounce.dat" ]] \
      && echo "$((SECONDS-s)) s" > "${d}/DONE" \
      && echo "[ok]   ${name} ($((SECONDS-s)) s) $(date +%H:%M:%S)" \
      || echo "[FALLO] ${name} -> ${d}/stderr.log"
}
export -f run_case; export OUT INPUT CLDIR TABLE

ang() { grep "^$2 " "${CLDIR}/orientaciones_$1.txt" | awk '{print $2, $3, $4}'; }
declare -A WIN=([11.03]="20 34" [18.64]="30 45" [28.15]="40 54" [41.47]="50 63" [58.6]="61 74" [79.53]="73 85")

CASES=()
# A: cara plana
for k in $(seq -w 1 20); do CASES+=("A${k}_h41.47 79 41.47 $(ang D017 ${k}) -1 -1"); done
# B: fuerza fina
for k in 11 20 09; do
    for h in 79.53 58.6 41.47 28.15 18.64 11.03; do CASES+=("B${k}_h${h} 79 ${h} $(ang D016 ${k}) ${WIN[$h]}"); done
done
# C: sweep N con orientaciones (orientacion k, luego los 3 N y las 4 alturas)
for k in $(seq -w 1 10); do
    for n in 13 55 87; do
        for h in 58.6 41.47 28.15 18.64; do CASES+=("C${n}_O${k}_h${h} ${n} ${h} $(ang D016 ${k}) -1 -1"); done
    done
done

echo "Casos (${#CASES[@]}), ${JOBS} en paralelo -> ${OUT}"
printf '  %s\n' "${CASES[@]}" | head -5; echo "  ..."; printf '  %s\n' "${CASES[@]}" | tail -3
[[ ${GO} -eq 0 ]] && { echo "[dry-run] No se lanzo nada. Repetir con --go."; exit 0; }
mkdir -p "${OUT}"
printf '%s\n' "${CASES[@]}" | xargs -P "${JOBS}" -I '{}' bash -c 'run_case {}'
echo "FIN $(date)"
