#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────────────────────
# HEA FeNiCoCrCu — 10 Ardışık Kaskad (Nötron PKA, 10 keV)
#
# Kullanım:
#   ./run_sequential.sh [lammps_komutu] [enerji_eV]
#
# Örnekler:
#   ./run_sequential.sh lmp_serial 10000   → 10 keV (varsayılan)
#   ./run_sequential.sh lmp_serial 5000    → 5 keV
# ─────────────────────────────────────────────────────────────────────────────

set -euo pipefail

LAMMPS=${1:-lmp_serial}
ENERGY_EV=${2:-10000}      # Am/Be nötron PKA → 10 keV
N_RUNS=10
LOGDIR="cascade_data/logs"
mkdir -p "${LOGDIR}"

echo "====== HEA Ardışık Kaskad — Nötron PKA ======"
echo "LAMMPS komutu : ${LAMMPS}"
echo "PKA enerjisi  : ${ENERGY_EV} eV ($(echo "scale=0; ${ENERGY_EV}/1000" | bc) keV)"
echo "Koşum sayısı  : ${N_RUNS}"
echo "=============================================="

# ── 0. Equilibrated yapı kontrolü ────────────────────────────────────────────
if [ ! -f "equilibrated/hea_300K.data" ]; then
    echo ">>> equilibrated/hea_300K.data bulunamadı, in.build çalıştırılıyor..."
    ${LAMMPS} -in in.build -log "${LOGDIR}/build.log" -screen none
    echo ">>> Yapı oluşturuldu."
else
    echo ">>> equilibrated/hea_300K.data mevcut, kullanılıyor."
fi

# ── 1-10. Ardışık kaskad koşumları ───────────────────────────────────────────
PREV_DATA="equilibrated/hea_300K.data"

for RUN in $(seq 1 ${N_RUNS}); do
    echo ""
    echo "─── Koşum ${RUN}/${N_RUNS} (${ENERGY_EV} eV PKA) ────────────────────"

    NEXT_DATA="cascade_data/run${RUN}_final.data"
    REGION_IDX=$(( RUN - 1 ))

    PKA_LINE=$(python3 find_pka.py "${PREV_DATA}" "${REGION_IDX}" "${ENERGY_EV}")
    echo "    PKA bilgisi: ${PKA_LINE}"
    eval "${PKA_LINE}"

    ${LAMMPS} \
        -v INFILE  "${PREV_DATA}"   \
        -v OUTFILE "${NEXT_DATA}"   \
        -v RUN_ID  "${RUN}"         \
        -v PKA_ID  "${PKA_ID}"      \
        -v VX      "${VX}"          \
        -v VY      "${VY}"          \
        -v VZ      "${VZ}"          \
        -in in.cascade              \
        -log "${LOGDIR}/run${RUN}.log" \
        -screen none

    echo "    → ${NEXT_DATA} yazıldı."
    PREV_DATA="${NEXT_DATA}"
done

echo ""
echo "====== Tüm koşumlar tamamlandı ======"
echo "DPA analizi için:"
echo "  python3 analyze_dpa.py"
