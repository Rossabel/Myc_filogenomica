# Análisis filogenómico de *Mycobacterium tuberculosis*

El trabajo muestra un pipeline bioinformático para el análisis filogenómico de genomas completos de *Mycobacterium tuberculosis* a partir de lecturas Illumina pareadas. Cubre desde el control de calidad de las lecturas hasta la reconstrucción de un árbol filogenómico de máxima verosimilitud para inferir las relaciones evolutivas entre los aislamientos.


---

## Contenido

1. [Objetivo](#objetivos)
2. [Flujo de trabajo](#flujo-de-trabajo)
3. [Datos](#datos)
4. [Requisitos e instalación](#requisitos-e-instalación)
5. [Estructura del repositorio](#estructura-del-repositorio)
6. [Descripción de cada etapa](#descripción-de-cada-etapa)
7. [Resultados](#resultados)
8. [Referencias](#referencias)

---

## Objetivos

Objetivo general:

Implementar un pipeline bioinformático reproducible para el análisis filogenómico de genomas completos de Mycobacterium tuberculosis.

Objetivos específicos:

1. Evaluar la calidad de las lecturas crudas y filtrar adaptadores y bases de baja calidad.
2. Alinear los genomas contra el genoma de referencia y evaluar la cobertura y profundidad.
3. Identificar SNPs de cada genoma.
4. Determinar el linaje y sublinaje de los genomas.
5. Reconstruir un árbol filogenómico de máxima verosimilitud.

---

## Flujo de trabajo

```
Lecturas crudas (FASTQ, SRA)
        │
        ▼
1. Control de calidad y filtrado ──── FastQC · Trimmomatic
        │
        ▼
2. Mapeo contra H37Rv ─────────────── BWA · Picard · samtools
        │
        ▼
3. Llamado de variantes ───────────── GATK · bcftools · VCFtools · SnpEff
        │                              (exclusión de regiones repetitivas PE/PPE)
        ├──────────────────────────┐
        ▼                          ▼
4. Linajes y sublinajes        5. Concatenación de SNPs
   KvarQ · SpoTyping · SITVIT2     (alineamiento multi-FASTA)
                                   │
                                   ▼
                               6. Árbol filogenómico
                                  RAxML-NG (ML, 1000 bootstrap)
```

---

## Datos

Se analizaron **68 genomas** de *M. tuberculosis* del BioProject: PRJNA707145, disponibles en el NCBI Sequence Read Archive (SRA):

- La lista completa está en [`SRR_Acc_List.txt`](SRR_Acc_List.txt)

```bash
# Lecturas (SRA Toolkit)
mkdir -p sra_data && cd sra_data
for sra in $(cat ../SRR_Acc_List.txt); do
  echo ">> Descargando #sra"
  prefetch "$sra" -o .
  fasterq-dump --split-files "$sra"
  gzip "${sra}_1.fastq" "${sra}_2.fastq"
done
```

**Genoma de referencia:** *M. tuberculosis* H37Rv, NC_000962.3 (NCBI). Debe guardarse como `mapeo/reference_H37Rv.fasta`.

---

## Requisitos e instalación

Los lenguajes de programción usados fueron: Bash (script base) y Phyton3

| Etapa | Herramientas externas |
|---|---|
| Control de calidad | FastQC 0.13.0 · MultiQC 1.35 · Trimmomatic PE 0.39 
| Mapeo | BWA-MEM 0.7.19 · SAMtools 1.25 · Picard MarkDuplicates 3.5.0 |
| Llamado y filtrado de variantes | GATK HaplotypeCaller 4.7.0.0 · BCFtools 1.25 · VCFtools 0.1.17 · SnpEff 5.4.0c |
| Linajes | KvarQ 0.12.2 · fast-lineage-caller 0.3.1 · SpoTyping 2.1 |
| Filogenia | RAxML-NG 2.0.4 |


---

## Estructura del repositorio

```
Myc_filogenomica/
├── README.md
├── SRR_Acc_List.txt
├── scripts/
│   ├── 01_qc_trimming.sh          # control de calidad y filtrado
│   ├── 02_alignment.sh            # mapeo y alineamiento
│   ├── 03_variant_calling.sh      # llamado de variantes
│   ├── 04_linajes.sh              # identificación de linajes
│   ├── 05_concatenar_snps.sh      # alineamiento de SNPs concatenados
│   ├── 06_arbol_raxml.sh          # árbol ML con RAxML-NG
└── results/                       
```

---

```

---

## Descripción de cada etapa

### 1. Control de calidad y filtrado de lecturas

- Evaluación de la calidad de las lecturas crudas con **FastQC**.
- Remoción de adaptadores y bases de baja calidad con **Trimmomatic** (modo pareado).
- Concatenación de reporte de calidad con **MultiQC**

### 2. Mapeo contra la referencia H37Rv

- Alineamiento de las lecturas filtradas contra H37Rv (NC_000962.3) con **BWA-MEM**.
- Ordenamiento e indexado con **samtools**.
- Eliminación de duplicados con **Picard MarkDuplicates**
- Evaluación de cobertura y profundidad con **samtools**

### 3. Llamado de variantes

- Llamado de variantes por muestra con **GATK** y **bcftools**.
- Filtros aplicados:
  - Calidad de mapeo (MQ) = 60
  - Profundidad mínima = 10 lecturas
  - Frecuencia alélica mínima = 0.75
- Exclusión de regiones repetitivas (familias **PE/PPE**) mediante una máscara.
- Combinación de los VCF de todas las muestras y selección de SNPs con **VCFtools**.
- Anotación funcional con **SnpEff**.

### 4. Determinación de linajes y sublinajes

- Asignación de linaje y sublinaje con **KvarQ** usando el esquema de SNPs de **Coll et al. (2014)**.
- Determinación del spoligotipo *in silico* con **SpoTyping** a partir de las lecturas filtradas.

### 5. Concatenación de SNPs

- Construcción de un alineamiento multi-FASTA con los SNPs concatenados de todas las muestras, a partir del VCF filtrado y sin regiones repetitivas.

### 6. Árbol filogenómico

- Árbol de máxima verosimilitud con **RAxML-NG** y **1000 réplicas de bootstrap**.
- Modelo de sustitución: `GTR+G+ASC_LEWIS`

---

## Resultados

Resumen de la corrida con los 68 genomas:

| Métrica | Valor |
|---|---|
| Genomas analizados | 68 |
| Control de calidad y filtrado de lecturas | fastqc_check_heatmap.png |
| SNPs tras excluir regiones repetitivas | 4579 |
| Archivo del alineamiento de SNPs | `snps_concatenados.fasta` |
| Árbol filogenómico | `arbol_RAxML.png` |
| Árbol filogenómico linajes | `arbol_RAxML_linajes_Coll2014.png` |

---

## Referencias

- Santos-Lazaro D, et al. (2021). Estudio genómico de tuberculosis extensamente resistente (XDR-TB) en Perú. `[completar: título exacto, revista, DOI]`
- Coll F, et al. (2014). A robust SNP barcode for typing *Mycobacterium tuberculosis* complex strains. *Nature Communications*, 5:4812.
- Bolger AM, Lohse M, Usadel B. (2014). Trimmomatic: a flexible trimmer for Illumina sequence data. *Bioinformatics*, 30(15):2114–2120.
- Li H, Durbin R. (2009). Fast and accurate short read alignment with Burrows–Wheeler transform. *Bioinformatics*, 25(14):1754–1760.
- McKenna A, et al. (2010). The Genome Analysis Toolkit. *Genome Research*, 20(9):1297–1303.
- Danecek P, et al. (2011). The variant call format and VCFtools. *Bioinformatics*, 27(15):2156–2158.
- Cingolani P, et al. (2012). A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. *Fly*, 6(2):80–92.
- Steiner A, et al. (2014). KvarQ: targeted and direct variant calling from fastq reads of bacterial genomes. *BMC Genomics*, 15:881.
- Xia E, Teo YY, Ong RT. (2016). SpoTyping: fast and accurate in silico Mycobacterium spoligotyping from sequence reads. *Genome Medicine*, 8:19.
- Couvin D, et al. (2019). Macro-geographical specificities of the prevailing tuberculosis epidemic as seen through SITVIT2. *Tuberculosis*, 116:S119–S131.
- Kozlov AM, et al. (2019). RAxML-NG: a fast, scalable and user-friendly tool for maximum likelihood phylogenetic inference. *Bioinformatics*, 35(21):4453–4455.

---

## Autor

`Kattery Rossabel`
