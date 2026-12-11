#!/bin/bash


# 1) LLAMADO DE VARIANTES CON GATK
# 2) FILTRADO POR MUESTRA CON BCFTOOLS
# 3) MÁSCARAS: BAJA COBERTURA Y REGIONES PE/PPE/PE-PGRS
# 4) UNIÓN DE MUESTRAS Y EXCLUSIÓN DE LAS MÁSCARAS (bcftools merge + VCFtools)
# 5) ANOTACIÓN CON SNPEFF


set -euo pipefail

referencia=mapeo/reference_H37Rv.fasta
ref_gff=mapeo/reference_H37Rv.gff
threads=4

#Crear índice .fai y un diccionario para la secuencia de referencia

[ -f "${referencia}.fai" ] || samtools faidx "$referencia"
[ -f "${referencia%.fasta}.dict" ] || gatk CreateSequenceDictionary -R "$referencia"

mkdir -p variantes/gatk_vcfs
mkdir -p variantes/filtered_vcfs


echo -e "\n ----------------------- PARTE 7: LLAMADO DE VARIANTES CON GATK -------------------------------- \n"

MQ=60
DP=10
FA=0.75

for bam in mapeo/alignment_picard/*_alignment_picard.bam; do
    nombre_base=$(basename "$bam" _alignment_picard.bam)

   echo -e "\n-------------- Procesando alineamiento: $nombre_base -----------------"

   if gatk HaplotypeCaller \
         -R "$referencia" \
         -I "$bam" \
         -O variantes/gatk_vcfs/"$nombre_base".vcf.gz \
         --sample-ploidy 1 \
         --native-pair-hmm-threads "$threads"; then

      echo -e "\n El alineamiento $nombre_base ha sido evaluado con GATK"

   else
      echo -e "\n El alineamiento $nombre_base no se ha podido evaluar con GATK"
      continue
   fi

   echo -e "\n --------Se esta aplicando los filtros a $nombre_base con bcftools----------------- \n"

   if bcftools norm -f "$referencia" -m -any variantes/gatk_vcfs/"$nombre_base".vcf.gz -Ou | \
      bcftools view -v snps \
                    -i "INFO/MQ>=${MQ} && FMT/DP>=${DP} && (FMT/AD[0:1] / FMT/DP)>=${FA}" \
                -Oz -o variantes/filtered_vcfs/"$nombre_base".filtered.vcf.gz; then
      bcftools index -t variantes/filtered_vcfs/"$nombre_base".filtered.vcf.gz

      echo -e "\n Se filtró el alineamiento $nombre_base con bcftools"

   else 
      echo -e "\n El alineamiento $nombre_base no se ha podido filtrar"
   fi

done


echo -e "\n-------------- PARTE 8: FILTRADO Y EXCLUSIÓN DE PROFUNDIDAD Y FAMILIAS PE,PPE---------------------------\n"


depth_files=(mapeo/alignment_metrics/*_depth.txt)
n_muestras=20 #cambiar el numero de muestras si es necesario
max_falta=0.10

mkdir -p variantes/mascaras
mkdir -p variantes/merged_vcfs

#Baja cobertura: posiciones con profundidad < 10 en >= max_falta de las muestras

echo -e "---------Realizando el filtrado de pocisiones por profundidad------"

awk -v min="$DP" \
    -v n="$n_muestras" \
    -v frac="$max_falta" \
    '$3 < min { c[$2]++; chr=$1 } END {for (p in c) if (c[p] >= frac*n) print chr"\t"p-1"\t"p }' \
    "${depth_files[@]}" | \
    sort -k2,2n > variantes/mascaras/baja_cobertura.bed


#Regiones PE/PPE/PE-PGRS

echo -e "\n-----------Realizando el filtrado de regiones PE/PPE/PE-PGRS---------"

awk -F'\t' '$3=="CDS" { a=$9; gsub("%20"," ",a);
            if (a ~ /PE family|PPE family|PE-PGRS|PE_PGRS|PPE-MPTR/) print $1"\t"$4-1"\t"$5 }' "$ref_gff" | \
    sort -k1,1 -k2,2n > variantes/mascaras/PE_PPE.bed

echo -e "Se identificaron posiciones con baja cobertura: $(wc -l < variantes/mascaras/baja_cobertura.bed)"
echo -e "Se identificaron regiones PE/PPE/PE-PGRS: $(wc -l < variantes/mascaras/PE_PPE.bed) (H37Rv tiene alrededor de 170 genes)"


cat variantes/mascaras/baja_cobertura.bed variantes/mascaras/PE_PPE.bed | \
    sort -k1,1 -k2,2n > variantes/mascaras/excluir.bed

echo -e "\n ----- Se generó en archivo excluir.bed con las posiciones---------"

echo -e "\n --------- Realizando la unión de muestras para la exclusión--------\n"

ls variantes/filtered_vcfs/*.filtered.vcf.gz > variantes/merged_vcfs/lista_vcfs.txt

n_vcfs=$(wc -l < variantes/merged_vcfs/lista_vcfs.txt)

echo -e "\n VCF filtrados a unir: $n_vcfs (archivos de profundidad: $n_muestras)"

 if [ "$n_vcfs" -lt 2 ]; then
    echo "ERROR: se necesitan al menos 2 VCF filtrados para unirlos" >&2
    exit 1
 fi

bcftools merge -0 -m snps -l variantes/merged_vcfs/lista_vcfs.txt -Oz -o variantes/merged_vcfs/merged.snps.vcf.gz
bcftools index -t variantes/merged_vcfs/merged.snps.vcf.gz

echo -e "\nNúmero de SNPs después de unir muestras: $(bcftools view -H variantes/merged_vcfs/merged.snps.vcf.gz | wc -l)\n"

echo -e "\n--------Realizando la exlusión de filtros----------\n"

vcftools --gzvcf variantes/merged_vcfs/merged.snps.vcf.gz \
         --exclude-bed variantes/mascaras/excluir.bed \
         --recode --recode-INFO-all \
         --out variantes/merged_vcfs/merged.snps.sin_repetitivas

echo -e "\n-------Numero de SNPs despues de la exclusión: $(grep -vc '^#' variantes/merged_vcfs/merged.snps.sin_repetitivas.recode.vcf || true)"

echo -e "\n----------------------------------------------------------------------"
echo -e "\n---------------------- PARTE 9: ANOTACIÓN CON SNPEFF-----------------------------------"
echo -e "-----------------------------------------------------------------------------\n"


echo -e "\n-------Realizando la anotación con snpeff-----------------------------\n"

snpeff_db="Mycobacterium_tuberculosis_h37rv"

echo -e "NC_000962.3\tChromosome" > variantes/merged_vcfs/rename_chr.txt
 
bcftools annotate --rename-chrs variantes/merged_vcfs/rename_chr.txt \
       variantes/merged_vcfs/merged.snps.sin_repetitivas.recode.vcf \
       -Ov -o variantes/merged_vcfs/merged.snps.sin_repetitivas.snpeff.vcf

snpEff ann -stats variantes/merged_vcfs/snpeff_resumen.html "$snpeff_db" \
       variantes/merged_vcfs/merged.snps.sin_repetitivas.snpeff.vcf \
       > variantes/merged_vcfs/merged.snps.anotado.vcf

echo -e "\n -----------------------------------------------------------------"
echo -e "----------------LLAMADO, FILTRADO, EXCLUSIÓN Y ANOTACIÓN DE VARIANTES COMPLETOS -------------------------"
echo -e "-------------------------------------------------------------------------"

