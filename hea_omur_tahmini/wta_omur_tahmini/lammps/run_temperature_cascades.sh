#!/bin/bash
# FeNiCoCrCu HEA — Sıcaklık Etkisi Kaskad Koşumları
# 300K / 500K / 700K — 5 ardışık kaskad her sıcaklıkta
# Kullanım: bash run_temperature_cascades.sh

LAMMPS=/usr/local/bin/lmp
N_RUNS=5

# LAMMPS binary
if   [ -f /usr/local/bin/lmp ];        then LAMMPS=/usr/local/bin/lmp
elif [ -f /opt/homebrew/bin/lmp ];     then LAMMPS=/opt/homebrew/bin/lmp
elif [ -f "$HOME/lammps/build/lmp" ];  then LAMMPS=$HOME/lammps/build/lmp
elif [ -f /usr/local/bin/lammps ];     then LAMMPS=/usr/local/bin/lammps
elif command -v lmp_serial &>/dev/null; then LAMMPS=$(command -v lmp_serial)
elif command -v lmp &>/dev/null;        then LAMMPS=$(command -v lmp)
else echo "HATA: LAMMPS bulunamadi"; exit 1; fi

echo "LAMMPS: $LAMMPS"
mkdir -p equilibrated cascade_data_T

find_pka() {
    python3 find_pka.py "$1" 2>/dev/null | tail -1
}

# ── Her sıcaklık için ───────────────────────────────────────────────────────
for TEMP in 500 700; do
    echo ""
    echo "══════════════════════════════════════"
    echo "  SICAKLIK: ${TEMP} K"
    echo "══════════════════════════════════════"

    EQUIL="equilibrated/hea_${TEMP}K.data"

    # 1. Denge yapısı oluştur (yoksa)
    if [ ! -f "$EQUIL" ]; then
        echo ">>> ${TEMP} K denge yapisi olusturuluyor..."
        $LAMMPS -in in.build_T -v TEMP $TEMP > logs/build_T${TEMP}.log 2>&1
        if [ ! -f "$EQUIL" ]; then
            echo "HATA: $EQUIL olusturulamadi"; exit 1
        fi
        echo ">>> $EQUIL hazir."
    else
        echo ">>> $EQUIL mevcut, atlanıyor."
    fi

    # 2. Ardışık kaskadlar
    PREV="$EQUIL"
    for ((i=1; i<=N_RUNS; i++)); do
        OUT="cascade_data_T/run_T${TEMP}_${i}_final.data"
        DUMP="cascade_data_T/dump_T${TEMP}_${i}.lammpstrj"

        # PKA seç: bölge indeksi = koşum numarası-1 (0-4), 50 keV
        REGION_IDX=$(( (i - 1) % 10 ))
        PKA_INFO=$(python3 find_pka.py "$PREV" $REGION_IDX 50000 2>/dev/null | tail -1)
        PKA_ID=$(echo $PKA_INFO | awk -F'[= ]' '{for(j=1;j<=NF;j++) if($j=="PKA_ID") print $(j+1)}')
        VX=$(echo $PKA_INFO | awk -F'[= ]' '{for(j=1;j<=NF;j++) if($j=="VX") print $(j+1)}')
        VY=$(echo $PKA_INFO | awk -F'[= ]' '{for(j=1;j<=NF;j++) if($j=="VY") print $(j+1)}')
        VZ=$(echo $PKA_INFO | awk -F'[= ]' '{for(j=1;j<=NF;j++) if($j=="VZ") print $(j+1)}')

        echo ">>> T=${TEMP}K Run ${i}: PKA_ID=$PKA_ID VX=$VX VY=$VY VZ=$VZ"

        $LAMMPS -in in.cascade_T \
            -v INFILE "$PREV" \
            -v OUTFILE "$OUT" \
            -v RUN_ID "${TEMP}${i}" \
            -v PKA_ID "$PKA_ID" \
            -v VX "$VX" -v VY "$VY" -v VZ "$VZ" \
            -v TEMP "$TEMP" \
            > "logs/cascade_T${TEMP}_run${i}.log" 2>&1

        if [ -f "$OUT" ]; then
            echo "    ✓ $OUT"
            PREV="$OUT"
        else
            echo "    ✗ HATA: $OUT olusturulamadi"
            break
        fi
    done
done

echo ""
echo "══════════════════════════════════════"
echo "Tamamlandi. DPA analizi yapiliyor..."
python3 analyze_element_dpa_T.py
echo "══════════════════════════════════════"
