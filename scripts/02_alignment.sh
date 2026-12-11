#!/bin/bash

#  1) ALINEAMIENTO CON BWA
#  2) ELIMINACIÓN DE DUPLICADOS CON PICARD
#  3) ANÁLISIS DE COBERTURA Y PROFUNDIDAD CON SAMTOOLS

set -o pipefail

echo -e "\n --------------- PARTE 4: ALINEAMIENTO CON BWA MEM ---------------- \n"

referencia=mapeo/reference_H37Rv.fasta
threads=4

mkdir -p mapeo/alignment_bam
mkdir -p mapeo/alignment_picard
mkdir -p mapeo/alignment_metrics

echo -e "\n ----------- Indexando el genoma de referencia: H37Rv -------------- \n"

bwa index "$referencia"


for fwd in calidad/trimmed_reads/*_1_paired.fastq.gz; do

   rev="${fwd/_1_paired.fastq.gz/_2_paired.fastq.gz}"
   nombre_base=$(basename "$fwd" _1_paired.fastq.gz)

   echo -e "\n----------- Alineando secuencia Paired-End: $nombre_base ------------------ \n"

   bwa mem -t "$threads" \
       -R "@RG\tID:${nombre_base}\tSM:${nombre_base}\tPL:ILLUMINA\tLB:${nombre_base}" \
       "$referencia" "$fwd" "$rev" | \
       samtools view -Sb | \
       samtools sort -o mapeo/alignment_bam/"$nombre_base"_alignment_sorted.bam 

  if [ $? -eq 0 ]; then
     samtools index mapeo/alignment_bam/"$nombre_base"_alignment_sorted.bam
     echo -e "\n La secuencia $nombre_base ha sido alineada y ordenada"

  else
     echo -e "\n La secuencia $nombre_base no se ha alineado"
     continue
  fi


  echo -e "\n ---------------------- PARTE 5: ELIMINACIÓN DE DUPLICADOS CON PICARD ----------------- \n"

  echo -e "\n --------------- Removiendo duplicados para la secuencia: $nombre_base ---------------------- \n"

  picard MarkDuplicates \
        I=mapeo/alignment_bam/"$nombre_base"_alignment_sorted.bam\
        O=mapeo/alignment_picard/"$nombre_base"_alignment_picard.bam\
        M=mapeo/alignment_metrics/"$nombre_base"_picard_metrics.txt\
        REMOVE_DUPLICATES=true

  if [ $? -eq 0 ]; then
     samtools index mapeo/alignment_picard/"$nombre_base"_alignment_picard.bam
     echo -e "\n Se han recortado los duplicados de la secuencia $nombre_base"

  else
     echo -e "\n No se pudo recortar los duplicados de la secuencia $nombre_base"
     continue
  fi

  echo -e "\n ---------------- PARTE 6: ANALISIS DE ALINEAMIENTO CON SAMTOOLS -------------"

  echo -e "\n -------- Evaluando estadísticas de alineamiento de $nombre_base ---------- \n"

  samtools flagstat mapeo/alignment_picard/"$nombre_base"_alignment_picard.bam > mapeo/alignment_metrics/"$nombre_base"_flagstat.txt
  samtools coverage mapeo/alignment_picard/"$nombre_base"_alignment_picard.bam > mapeo/alignment_metrics/"$nombre_base"_coverage.txt
  samtools stats mapeo/alignment_picard/"$nombre_base"_alignment_picard.bam > mapeo/alignment_metrics/"$nombre_base"_stats.txt
  samtools depth -a mapeo/alignment_picard/"$nombre_base"_alignment_picard.bam > mapeo/alignment_metrics/"$nombre_base"_depth.txt

  echo -e "\n ------ ALINEAMIENTO Y LIMPIEZA COMPLETA PARA LA SECUENCIA $nombre_base -------- \n"

done

echo -e "\n ---------------------------------------------------------------------------"
echo -e "-------TODAS LAS SECUENCIAS FUERON MAPEADAS, LIMPIADAS Y EVALUADAS-----------"
echo -e "\n ------------------------------------------------------------------------- \n"
