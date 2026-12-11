#!/bin/bash

#Control de calidad y filtrado de lecturas paired-end de Illumina

#  1) FastQC para evaluación de calidad de lecturas crudas
#  2) MultiQC para reporte de calidad
#  3) Trimmomatic (PE) para filttado de lecturas de mala calidad
#  4) FastQC para evaluación de calidad de lecturas filtradas
#  5) MultiQC para reporte de calidad



echo -e "\n ------------ PARTE 1: EVALUACIÓN DE CALIDAD DE RAW READS ------------- \n"

mkdir -p calidad/fastqc_raw_reads

for secuencia in sra_data/*.fastq.gz; do
   
   echo -e "\nEvaluando fastqc para $secuencia"
   fastqc "$secuencia" -o calidad/fastqc_raw_reads
   
   if [ $? -eq 0 ];then
      echo -e "\n $secuencia ha sido evaluada correctamente"

   else
      echo -e "\n Hubo un error al evaluar $secuencia"
   fi

done

#Reporte con MultiQC

echo -e "\n --------- GENERANDO REPORTE CON MULTIQC --------- \n"

multiqc calidad/fastqc_raw_reads -o calidad/fastqc_raw_reads && echo -e "\n El reporte de MultiQC está listo"


echo -e "\n -------------- PARTE 2: FILTRADO DE LECTURAS CON TRIMMOMATIC ------------ \n"

mkdir -p calidad/trimmed_reads

threads=4
leading=10
trailing=10
window=4:20
minlen=40
adapter=/NexteraPE-PE.fa

for fwd in sra_data/*_1.fastq.gz; do

   rev="${fwd/_1.fastq.gz/_2.fastq.gz}"
   nombre_base=$(basename "$fwd" _1.fastq.gz)

  echo -e "\n-----------------------------------------------------------------"
  echo -e "\n-----Ejecutando Trimmomatic para secuencia Paired-end: $nombre_base"
  echo -e "----------------------------------------------------------------------"

  trimmomatic PE -threads "$threads" \
     "$fwd" "$rev" \
     calidad/trimmed_reads/${nombre_base}_1_paired.fastq.gz calidad/trimmed_reads/${nombre_base}_1_unpaired.fastq.gz \
     calidad/trimmed_reads/${nombre_base}_2_paired.fastq.gz calidad/trimmed_reads/${nombre_base}_2_unpaired.fastq.gz \
     ILLUMINACLIP:"$adapter":2:30:10 SLIDINGWINDOW:"$window" LEADING:"$leading" TRAILING:"$trailing" MINLEN:"$minlen"

  if [ $? -eq 0 ]; then
     echo -e "\n --------Secuencia $nombre_base ya fue filtrada!----------------"

  else
     echo -e "\n -------- La secuencia $nombre_base no pudo ser procesada---------"
  fi

done

echo -e "\n---------- Todas las secuencias han sido procesadas con Trimmomatic------"


#EVALUACIÓN DE CALIDAD DE LAS LECTURAS FILTRADAS

echo -e "\n ------------ PARTE 3: EVALUACIÓN DE CALIDAD DE TRIMMED READS ------------- \n"

mkdir -p calidad/fastqc_trimmed_reads

for secuencia in calidad/trimmed_reads/*_paired.fastq.gz; do

   echo -e "\nEvaluando fastqc para secuencia $secuencia trimmeada"
   fastqc "$secuencia" -o calidad/fastqc_trimmed_reads

   if [ $? -eq 0 ];then
      echo -e "\n $secuencia trimmeada ha sido evaluada correctamente"

   else
      echo -e "\n Hubo un error al evaluar $secuencia trimmeada"
   fi

done

#Reporte con MultiQC

echo -e "\n --------- GENERANDO REPORTE CON MULTIQC --------- \n"

multiqc calidad/fastqc_trimmed_reads -o calidad/fastqc_trimmed_reads && echo -e "\n El reporte se ha generado correctamente"

echo -e "\n TODAS LAS SECUENCIAS TRIMEADAS HAN SIDO EVALUADAS CON FASTQC"







