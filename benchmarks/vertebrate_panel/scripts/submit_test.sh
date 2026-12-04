#!/bin/bash
# Submit one LTR_peel test run as a Slurm job. Usage: submit_test.sh VARIANT ACC CORES WALLTIME
#   VARIANT  name of the run, and of the code copy PANEL_DIR/code_<VARIANT> unless CODE=<copy> names another
#   ACC      an accession in MANIFEST, or human_sub (PANEL_DIR/genomes/human_sub.fa with HUMAN_PROTEINS)
# Every run is one detection attempt with no genome masking (--fp-mask-threshold 1) and keeps its working tables.
# EXTRA="..." adds ltr_peel arguments, e.g. EXTRA="--fastltr all". Settings read from the environment by the test
# code (LTR_PEEL_OVL_PARTNERS, TESORTER2_SRC, ...) are passed on with --export=ALL. Appends to PANEL_DIR/jobs.tsv.
#   PANEL_DIR  folder that holds code_*/, genomes/, out/ and logs/ (default: the parent of this scripts/ folder)
#   MANIFEST   tab-separated table, column 1 accession, column 2 genome FASTA, column 6 protein FASTA
#   SBATCH_ACCOUNT, SBATCH_PARTITION (default shared)
set -euo pipefail
var=$1; acc=$2; ncpu=$3; wall=$4
S=$(cd "$(dirname "$0")" && pwd); T=${PANEL_DIR:-$(dirname "$S")}
code=${CODE:-$var}
[[ -d $T/code_$code/src/ltr_peel ]] || { echo "error: no code copy $T/code_$code" >&2; exit 1; }
if [[ $acc == human_sub ]]; then genome=$T/genomes/human_sub.fa; prot=${HUMAN_PROTEINS:?set HUMAN_PROTEINS}
else IFS=$'\t' read -r genome prot < <(awk -F'\t' -v a="$acc" '$1 == a {print $2 "\t" $6}' "${MANIFEST:?set MANIFEST}"); fi
[[ -s $genome && -s $prot ]] || { echo "error: no genome or proteins for $acc" >&2; exit 1; }
out=$T/out/$acc.$var; mkdir -p "$T/logs"
[[ -f $out/TEST_DONE ]] && { echo "$acc.$var already done"; exit 0; }
jid=$(sbatch --parsable -p "${SBATCH_PARTITION:-shared}" ${SBATCH_ACCOUNT:+-A "$SBATCH_ACCOUNT"} -n 1 -c "$ncpu" -t "$wall" \
  --signal=B:USR1@300 --export=ALL -J "lt_${var}_$acc" -o "$T/logs/$acc.$var.%j.log" \
  --wrap "exec bash $S/run_test.sh $T/code_$code $genome $prot $out ${acc}_LTRs --strand-recovery sensitive --mutation-rate 2.2e-9 --no-plots --fp-mask-threshold 1 --keep-intermediates ${EXTRA:-}")
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$jid" "$acc" "$var" "$ncpu" "$wall" "$(date -Is)" >> "$T/jobs.tsv"
echo "$jid $acc.$var ${ncpu}c $wall"
