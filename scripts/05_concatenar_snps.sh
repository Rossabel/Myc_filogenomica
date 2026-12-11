#!/bin/bash

# 1) CONCATENACIÓN DE SNPS (Python script)

# Requisitos: bcftools, python3, psdm, Rscript (tener instalados paquetes de R adegenet, igraph y ape)
# Requisitos: tener el excel de la metadata, debe tener columnas muestra y fecha

set -euo pipefail

vcf=variantes/merged_vcfs/merged.snps.sin_repetitivas.recode.vcf
depth_dir=mapeo/alignment_metrics  # archivos <muestra>_depth.txt (col2 = posición, col3 = profundidad)
outdir=conglomerados
profundidad=10

mkdir -p "$outdir"


echo -e "\n------------------------ CONCATENACIÓN DE SNPs -------------------------\n"

python3 - "$vcf" "$depth_dir" "$profundidad" "$outdir" <<'PY'

import os
import subprocess
import sys

vcf, depth_dir, profundidad, outdir = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]

samples=subprocess.check_output(["bcftools", "query", "-l", vcf], text=True).split()
n_samples=len(samples)
posiciones=[]
seqs=[[] for _ in range(n_samples)]

proc = subprocess.Popen(
        ["bcftools", "query", "-f", "%POS\t%REF\t%ALT[\t%GT]\n", vcf],
        stdout=subprocess.PIPE, text=True)

for line in proc.stdout:
    fila=line.rstrip("\n").split("\t")
    posiciones.append(int(fila[0]))
    referencia=fila[1]
    alt=fila[2].split(",")
    for i in range(n_samples):
        genotipo=fila[3+i].replace("|","/").split("/")[0]
        if genotipo == "0":
          base=referencia
        elif genotipo.isdigit() and 1 <= int(genotipo) <= len(alt):
           base=alt[int(genotipo)-1]
        else:
           base="N"
        seqs[i].append(base if len(base) == 1 and base in "ACGT" else "N")

if proc.wait() != 0:
   sys.exit("ERROR: bcftools query falló")

print(f"Muestras: {n_samples} | SNPs: {len(posiciones)}")

#Asignar "N" a las posiciones con profundidad <10 en cada muestra

idx=set(posiciones)
for k, s in enumerate(samples):
    ruta_falla = os.path.join("variantes/mascaras", f"{s}.falla.pos")
    if os.path.exists(ruta_falla):
        pos_falla = {int(l) for l in open(ruta_falla) if l.strip()}
        for j, p in enumerate(posiciones):
            if p in pos_falla:
                seqs[k][j] = "N"
    else:
        print(f"WARNING: no se encontró {ruta_falla}; la muestra {s} no marca N por filtros fallidos", file=sys.stderr)

    ruta_sample=os.path.join(depth_dir, f"{s}_depth.txt")
    if not os.path.exists(ruta_sample):
       print(f"WARNING: no se encontró {ruta_sample}; la muestra {s} no se asigna con N por baja cobertura", file=sys.stderr)
       continue
    pos_interes=set()
    with open(ruta_sample) as fh:
         for l in fh:
             columnas=l.split()
             if len(columnas) < 3:
                continue
             try:
                p, d = int(columnas[1]), int(columnas[2])
             except ValueError:
                continue
             if p in idx and d >= profundidad:
                pos_interes.add(p)
         for j, p in enumerate(posiciones):
             if p not in pos_interes:
                seqs[k][j]="N"

with open(os.path.join(outdir, "snps_concatenados.fasta"), "w") as out:
         for s, sq in zip(samples, seqs):
             out.write(f">{s}\n{''.join(sq)}\n")

with open(os.path.join(outdir, "snps_posiciones.txt"), "w") as out:
          out.write("\n".join(map(str, posiciones)) + "\n")

with open(os.path.join(outdir, "snps_n_por_muestra.tsv"), "w") as out:
         out.write("muestra\tn_N\tpct_N\n")
         for s, sq in zip(samples, seqs):
             nn=sq.count("N")
             out.write(f"{s}\t{nn}\t{100*nn/max(len(sq),1):.2f}\n")

PY

echo -e "\n Se ha generado el FASTA: $outdir/snps_concatenados.fasta"
echo -e "Porcentaje de N por muestra (revisar valores altos): $outdir/snps_n_por_muestra.tsv"

