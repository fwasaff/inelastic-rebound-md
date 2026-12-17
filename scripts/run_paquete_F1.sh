#!/bin/bash
# ==============================================================================
# run_paquete_F1.sh -- F1 de la línea B (D-020): paquete de onda superficial.
# Declaración: docs/protocolo/2026-12-16_F1_paquete_onda_declaracion_previa.md
#
#   bash scripts/run_paquete_F1.sh todo        # V3 → puerta → producción (4 en paralelo)
#   bash scripts/run_paquete_F1.sh una NOMBRE  # una corrida (usado por `todo`)
#
# Requiere data/outputs/activo/paquete_F1/relax_N{24,36}.data (lammps/in.paquete_relax).
# ==============================================================================
set -uo pipefail
R="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="$R/data/outputs/activo/paquete_F1"
export OMP_NUM_THREADS=1
PY=python3

# nombre → dir eps N t_total semilla(1 = relativa, 0 = sin ruido)
spec() {
    case "$1" in
        V3_100)          echo "100 0.0004 24 100 0" ;;
        V3_110)          echo "110 0.0004 24 100 0" ;;
        P110_e0.060_N36) echo "110 0.060 36 500 1" ;;
        P*_e*)           local d=${1:1:3} e=${1#*_e}; echo "$d $e 24 500 1" ;;
        *) echo "spec desconocida: $1" >&2; return 1 ;;
    esac
}

pe_ref() {   # etotal (todos los átomos; fijos sin KE) de la losa relajada (una vez por N)
    local N=$1 f="$OUT/pe_ref_N$1.txt"
    [[ -s "$f" ]] && return 0
    local tmp; tmp=$(mktemp -d "$OUT/peref.XXXX")
    (cd "$tmp" && lmp -in "$R/lammps/in.paquete_onda" -var data "$OUT/relax_N$N.data" \
        -var t_total 0 -var T_seed 0 -log log -screen none)
    awk '$1=="0" && NF==5 {print $5; exit}' "$tmp/log" > "$f"
    rm -rf "$tmp"
}

una() {
    local nom=$1; read -r d e N T sem <<<"$(spec "$nom")"
    local dir="$OUT/$nom"
    mkdir -p "$dir" && cd "$dir" || return 1
    ln -sf "../relax_N$N.data" relax.data
    pe_ref "$N"; cp "$OUT/pe_ref_N$N.txt" pe_ref.txt
    $PY "$R/scripts/generar_paquete.py" relax.data paquete.data --dir "$d" --n 2 --eps "$e" > generar.log
    local ts=0
    if [[ "$sem" == 1 ]]; then
        ts=$($PY -c "import json;m=json.load(open('paquete.json'));print('%.6g'%(1e-4*m['E_modo']/(1.5*m['n_moviles'])))")
    fi
    echo "$(date '+%F %T') INICIO $nom dir=$d eps=$e N=$N t=$T T_seed=$ts" >> "$OUT/cola.log"
    lmp -in "$R/lammps/in.paquete_onda" -var data paquete.data -var t_total "$T" \
        -var T_seed "$ts" -log lammps.log -screen none
    local rc=$?
    echo "$(date '+%F %T') FIN $nom rc=$rc" >> "$OUT/cola.log"
    [[ $rc -eq 0 ]] || return $rc
    $PY "$R/scripts/analizar_paquete.py" proyectar "$dir" > proyectar.log 2>&1
    echo "$(date '+%F %T') PROYECTADO $nom rc=$?" >> "$OUT/cola.log"
}

todo() {
    mkdir -p "$OUT"
    pe_ref 24; pe_ref 36
    echo "$(date '+%F %T') === V3 ===" >> "$OUT/cola.log"
    for n in V3_100 V3_110; do
        (spec_ok=1; read -r d e N T sem <<<"$(spec "$n")"
         mkdir -p "$OUT/$n"; cd "$OUT/$n"; ln -sf "../relax_N$N.data" relax.data
         cp "$OUT/pe_ref_N$N.txt" pe_ref.txt
         $PY "$R/scripts/generar_paquete.py" relax.data paquete.data --dir "$d" --n 2 --eps "$e" > generar.log
         lmp -in "$R/lammps/in.paquete_onda" -var data paquete.data -var t_total "$T" -var T_seed 0 \
             -log lammps.log -screen none) &
    done
    wait
    if ! $PY "$R/scripts/analizar_paquete.py" v3 "$OUT/V3_100" "$OUT/V3_110" >> "$OUT/cola.log" 2>&1; then
        echo "$(date '+%F %T') V3 NO PASA: no se lanza producción" >> "$OUT/cola.log"; exit 3
    fi
    echo "$(date '+%F %T') V3 PASA: producción" >> "$OUT/cola.log"
    printf '%s\n' P110_e0.060_N36 P100_e0.060 P110_e0.060 P100_e0.027 P110_e0.027 \
        P100_e0.012 P110_e0.012 P100_e0.004 P110_e0.004 P100_e0.0004 P110_e0.0004 \
        | xargs -P 4 -I{} bash "$R/scripts/run_paquete_F1.sh" una {}
    echo "$(date '+%F %T') === COLA TERMINADA ===" >> "$OUT/cola.log"
}

case "${1:-}" in
    todo) todo ;;
    una)  una "$2" ;;
    *) echo "uso: $0 todo | una NOMBRE"; exit 1 ;;
esac
