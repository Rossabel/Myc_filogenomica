#!/bin/bash

# Linaje (KvarQ), spoligotipo (SpoTyping) y sublinaje de Coll (fast-lineage-caller)
# para las muestras de SRR_Acc_List.txt.
#
# Uso (dentro de ~/tesis/Prueba_n_68):   conda activate entorno_linaje && ./linaje
# Requisitos: kvarq, SpoTyping y BLAST+ en el entorno activo; fast-lineage-caller
# en el entorno "lin_coll"; tabla_linajes.py en esta misma carpeta.

set -uo pipefail

LISTA="SRR_Acc_List.txt"
READS="calidad/trimmed_reads"
VCFS="variantes/filtered_vcfs"
SPOTYPING="/home/rossabel/tesis/SpoTyping/SpoTyping-v2.1-commandLine/SpoTyping.py"
ENV_COLL="lin_coll"
OUT_K="linajes/kvarq"
OUT_S="linajes/spoligo"
TMP="linajes/tmp"
TMPV="linajes/vcf_tmp"
LOG="linajes/errores.log"
COLL="linajes/coll2014.tsv"

mkdir -p "$OUT_K" "$OUT_S" "$TMP" "$TMPV"
: > "$LOG"

while read -r S <&3; do
    [ -z "$S" ] && continue
    R1="$READS/${S}_1_paired.fastq.gz"
    R2="$READS/${S}_2_paired.fastq.gz"

    # ---- 1) KvarQ y 2) SpoTyping (usan las lecturas) ----
    if [ -s "$OUT_K/$S.json" ] && [ -s "$OUT_S/$S" ]; then
        :   # ya procesada
    elif [ ! -s "$R1" ] || [ ! -s "$R2" ]; then
        echo "[FALTA] $S: no encuentro $R1 o $R2" | tee -a "$LOG"
    else
        if [ ! -s "$OUT_K/$S.json" ]; then
            echo "[KvarQ] $S"
            zcat "$R1" "$R2" > "$TMP/$S.fastq"
            kvarq scan -l MTBC/phylo "$TMP/$S.fastq" "$OUT_K/$S.json" \
                2>> "$LOG" || echo "[ERROR KvarQ] $S" | tee -a "$LOG"
            rm -f "$TMP/$S.fastq"
        fi
        if [ ! -s "$OUT_S/$S" ]; then
            echo "[SpoTyping] $S"
            python "$SPOTYPING" --noQuery -O "$OUT_S" -o "$S" "$R1" "$R2" \
                2>> "$LOG" || echo "[ERROR SpoTyping] $S" | tee -a "$LOG"
        fi
    fi
done 3< "$LISTA"

# ---- 3) Sublinaje de Coll (usa los VCF filtrados; se recalcula en cada corrida) ----
: > "$COLL"
while read -r S <&3; do
    [ -z "$S" ] && continue
    V="$VCFS/$S.filtered.vcf.gz"
    if [ ! -s "$V" ]; then
        echo "[FALTA] $S: no encuentro $V" | tee -a "$LOG"
        continue
    fi
    echo "[Coll] $S"
    if zcat "$V" | awk '/^#/ || $7=="PASS" || $7=="."' > "$TMPV/$S.vcf"; then
        conda run -n "$ENV_COLL" fast-lineage-caller "$TMPV/$S.vcf" --noheader \
            >> "$COLL" 2>> "$LOG" || echo "[ERROR Coll] $S" | tee -a "$LOG"
    else
        echo "[ERROR VCF] $S" | tee -a "$LOG"
    fi
    rm -f "$TMPV/$S.vcf"
done 3< "$LISTA"

# ---- 4) Tablas ----
kvarq summarize "$OUT_K"/*.json > linajes/linajes_kvarq.csv

: > linajes/spoligotipos.tsv
while read -r S <&3; do
    [ -s "$OUT_S/$S" ] && cat "$OUT_S/$S" >> linajes/spoligotipos.tsv
done 3< "$LISTA"

python tabla_linajes.py

echo
echo "Conteo de sublinajes (coll2014):"
tail -n +2 linajes/tabla_linajes.tsv | cut -f3 | sort | uniq -c
echo "Tabla final: linajes/tabla_linajes.tsv"
echo "Errores (si los hubo): $LOG"

