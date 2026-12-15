#!/usr/bin/env bash
# Score every method with CheckM2 + GUNC on a machine that can download their databases (not possible in the authoring sandbox).
# Needs: git lfs pull (assembly), conda/mamba, ~6 GB free disk.
#   mamba create -n q -c conda-forge -c bioconda checkm2 gunc binette dastool && conda activate q
#   checkm2 database --download --path ./db_checkm2 ; gunc download_db ./db_gunc
# Usage: bash scripts/run_quality.sh [threads]
set -euo pipefail
T=${1:-4}; RD=results/real/ERR13958310; FA=data/assemblies/ERR13958310_1500/final.contigs.fa
CFG=configs/real_ERR13958310.yaml
[ "$(head -c 7 "$FA")" = "version" ] && { echo "assembly is an LFS pointer: run git lfs pull"; exit 1; }
for A in ${VARIANTS:-assignments assignments_min200kb}; do
  P=$([ $A = assignments ] && echo raw || echo min200kb)
  for S in consensus confidence_guided adaptive_refinement; do
    python -m src.cli --config $CFG audit --assignments $RD/$A.csv --out $RD/q_${P}_$S --strategy $S --run-id q_${P}_$S
    python scripts/write_consensus_bins.py --assembly $FA --decisions $RD/q_${P}_$S/decisions.csv --out $RD/bins/${P}_$S
  done
  for TOOL in metabat maxbin vamb; do   # raw binners, same filter, for the baseline rows
    python - "$RD/$A.csv" "${TOOL}_bin" "$RD/q_${P}_$TOOL.csv" <<'PY'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1]); pd.DataFrame({"contig_id": d.contig_id, "final_cluster": d[sys.argv[2]].apply(lambda x: None if pd.isna(x) else f"{sys.argv[2]}_{int(x)}")}).to_csv(sys.argv[3], index=False)
PY
    python scripts/write_consensus_bins.py --assembly $FA --decisions $RD/q_${P}_$TOOL.csv --out $RD/bins/${P}_$TOOL
  done
done
GDB=$(find ./db_gunc -name "gunc_db_*.dmnd" 2>/dev/null | head -1 || true); true
for B in $RD/bins/*/; do M=$(basename $B)
  python scripts/checkm2_run.py predict -i $B -x fa -o $RD/quality/$M/checkm2 -t $T --database_path ./db_checkm2/CheckM2_database/uniref100.KO.1.dmnd --force
  n_in=$(ls $B | wc -l); n_out=$(( $(wc -l < $RD/quality/$M/checkm2/quality_report.tsv) - 1 ))
  echo "CHECKM2 $M: $n_out of $n_in bins scored"
  [ -n "$GDB" ] && gunc run -d $B -e .fa -o $RD/quality/$M/gunc -r "$GDB" -t $T || echo "GUNC skipped for $M (no db / failed)"
done
# Binette needs the per-tool bin dirs (same ones as above); DAS Tool needs contig2bin tables
[ -d $RD/bins/min200kb_metabat ] && binette -d $RD/bins/min200kb_metabat $RD/bins/min200kb_maxbin $RD/bins/min200kb_vamb -c $FA --checkm2_db ./db_checkm2/CheckM2_database/uniref100.KO.1.dmnd -o $RD/quality/binette -t $T || true
python scripts/summarize_quality.py --root $RD/quality --out $RD/quality_summary.csv
