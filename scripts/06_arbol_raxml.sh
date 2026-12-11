#!/bin/bash
# run_raxmlng.sh — Árbol filogenómico de máxima verosimilitud (RAxML-NG)
set -euo pipefail

ALN="conglomerados/snps_concatenados.fasta"
OUTDIR="filogenia/raxmlng"
PREFIX="${OUTDIR}/xdr_tb"
MODEL="GTR+G"     # GTR por AIC; ASC_LEWIS corrige por usar solo sitios variables
THREADS=8
BS=1000
SEED=12345
OUTGROUP="ERR181435"        # cepa de Linaje 7 usada como raíz en el artículo

mkdir -p "$OUTDIR"

# 1. Verificar el alineamiento (duplicados, sitios no informativos, formato)
raxml-ng --check --msa "$ALN" --model "$MODEL" --prefix "${PREFIX}_check"

# 2. Comprimir/parsear a formato binario para acelerar las búsquedas
raxml-ng --parse --msa "$ALN" --model "$MODEL" --prefix "${PREFIX}_parse"

# 3. Búsqueda del mejor árbol: 25 inicios aleatorios + 25 por parsimonia
raxml-ng --search \
  --msa "${PREFIX}_parse.raxml.rba" \
  --model "$MODEL" \
  --tree rand{25},pars{25} \
  --threads "$THREADS" \
  --seed "$SEED" \
  --prefix "${PREFIX}_ml"

# 4. Bootstrap no paramétrico estándar (1000 réplicas)
raxml-ng --bootstrap \
  --msa "${PREFIX}_parse.raxml.rba" \
  --model "$MODEL" \
  --bs-trees "$BS" \
  --threads "$THREADS" \
  --seed "$SEED" \
  --prefix "${PREFIX}_bs"

# 5. Comprobar convergencia del bootstrap (criterio MRE)
raxml-ng --bsconverge \
  --bs-trees "${PREFIX}_bs.raxml.bootstraps" \
  --threads "$THREADS" \
  --seed "$SEED" \
  --prefix "${PREFIX}_bsconv" || true

# 6. Mapear los soportes al mejor árbol de ML
raxml-ng --support \
  --tree "${PREFIX}_ml.raxml.bestTree" \
  --bs-trees "${PREFIX}_bs.raxml.bootstraps" \
  --threads "$THREADS" \
  --prefix "${PREFIX}_support"

# 7. Enraizar con la cepa de Linaje 7 (si está en el alineamiento)
if grep -q "^>${OUTGROUP}" "$ALN"; then
  python3 - "$OUTGROUP" "${PREFIX}_support.raxml.support" "${PREFIX}.rooted.tree" <<'PY'
import sys
from Bio import Phylo
og, src, dst = sys.argv[1], sys.argv[2], sys.argv[3]
t = Phylo.read(src, "newick")
t.root_with_outgroup({"name": og})
Phylo.write(t, dst, "newick")
PY
  echo "Árbol enraizado: ${PREFIX}.rooted.tree"
else
  echo "AVISO: ${OUTGROUP} no está en el alineamiento; el árbol queda sin enraizar."
  cp "${PREFIX}_support.raxml.support" "${PREFIX}.unrooted.tree"
fi

echo "Listo. Árbol final con soportes: ${PREFIX}_support.raxml.support"
