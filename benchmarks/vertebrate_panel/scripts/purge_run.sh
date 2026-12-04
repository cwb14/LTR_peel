#!/bin/bash
# Evaluate the false-family step of one finished test run (see purge_eval.py for the scenarios).
# Usage: purge_run.sh ACC [VARIANT]   -> results/ACC.VARIANT.purge/ACC.{report.txt,scenarios.tsv,families.tsv,fp_fraction.tsv}
#   PANEL_DIR  folder that holds out/, results/ and refs/ (default: the parent of this scripts/ folder)
#   BATCH_DIR  production runs made with mask-and-rerun on: <acc>/<acc>_LTRs_all_depth_LTR_cleaned.gff3
#   EDTA_DIR   EDTA outputs: <acc>/<acc>.fa.mod.EDTA.intact.gff3 and a TRF table <acc>/satellome/<acc>.trf
# refs/edta_rm2_label.tsv.gz holds the RepeatModeler2 label of every EDTA intact element.
set -euo pipefail
acc=$1; var=${2:-base}
S=$(cd "$(dirname "$0")" && pwd); T=${PANEL_DIR:-$(dirname "$S")}
: "${BATCH_DIR:?set BATCH_DIR to the folder of production runs}" "${EDTA_DIR:?set EDTA_DIR to the folder of EDTA outputs}"
E=$EDTA_DIR/$acc
[[ -f $T/out/$acc.$var/TEST_DONE ]] || { echo "error: $acc.$var not finished" >&2; exit 1; }
o=$T/results/$acc.$var.purge; mkdir -p "$o"
PYTHONDONTWRITEBYTECODE=1 "${PYTHON:-python3}" "$S/purge_eval.py" \
  --run-dir "$T/out/$acc.$var" --prefix "${acc}_LTRs" \
  --batch-gff "$BATCH_DIR/$acc/${acc}_LTRs_all_depth_LTR_cleaned.gff3" \
  --edta-intact "$E/$acc.fa.mod.EDTA.intact.gff3" --rm2-labels "$T/refs/edta_rm2_label.tsv.gz" \
  --trf "$E/satellome/$acc.trf" --out-prefix "$o/$acc" > "$o/$acc.report.txt"
rm -f "$o/$acc.edta_elements.tsv.gz"
column -t -s$'\t' "$o/$acc.scenarios.tsv" | cut -c1-220; cat "$o/$acc.fp_fraction.tsv"
