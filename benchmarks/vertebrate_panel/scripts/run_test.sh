#!/bin/bash
# Run one LTR_peel test variant from a frozen code copy, on the node's local disk, and keep the final
# outputs plus one tar of the working tables (not the whole work folder, which holds masked genome copies).
# Environment: LTR_PEEL_TOOLS_DIR must point at the helper tools (TEsorter2, Kmer2LTR, TRF-mod, ...). The ltr_peel
# conda environment must be active, or CONDA_SH (conda.sh) and CONDA_ENV name it. BLASTN_CAP_DIR, if set, is put
# first on PATH. It can hold a blastn wrapper that limits how many blastn processes run at once (LP_BLAST_MAX).
# Usage: run_test.sh CODE_DIR GENOME_FASTA PROTEINS OUTDIR PREFIX [extra ltr_peel args...]
#   CODE_DIR  folder holding src/ltr_peel (e.g. runs/ltr_peel_tests/code_base)
#   PREFIX    ltr_peel --out_prefix (e.g. GCA_901000725.3_LTRs)
# Writes OUTDIR/ltr_peel.log, run_stats.txt, the final GFF3/TSV/FASTA, intermediates.tar.gz, GyDB labels of the
# final elements (<PREFIX>.gydb.cls.tsv) and TEST_DONE.
# Exit codes: 0 ok, 1 setup error, 3 skipped chunks or disk errors in the log, 5 too little /tmp, 9 walltime.
set -uo pipefail
code=$(readlink -f "$1"); genome=$(readlink -f "$2"); prot=$(readlink -f "$3"); out=$4; P=$5; shift 5
MIN_LOCAL_GB=${MIN_LOCAL_GB:-60}
[[ -d $code/src/ltr_peel ]] || { echo "error: no src/ltr_peel under $code" >&2; exit 1; }
[[ -s $genome && -s $prot ]] || { echo "error: missing genome or proteins: $genome $prot" >&2; exit 1; }
export PYTHONPATH=$code/src PYTHONDONTWRITEBYTECODE=1
: "${LTR_PEEL_TOOLS_DIR:?set LTR_PEEL_TOOLS_DIR to the folder of helper tools}"; export LTR_PEEL_TOOLS_DIR
if [[ -n ${CONDA_SH:-} ]]; then
  source "$CONDA_SH"; conda activate "${CONDA_ENV:?set CONDA_ENV}" || { echo "error: cannot activate env $CONDA_ENV" >&2; exit 1; }
fi
mkdir -p "$out" && out=$(cd "$out" && pwd) || exit 1
[[ -f $out/TEST_DONE ]] && { echo "already done: $out"; exit 0; }
used=$(python3 -c 'import ltr_peel; print(ltr_peel.__file__)')
[[ $used == "$code"/src/ltr_peel/* ]] || { echo "error: python would run $used, not the copy in $code" >&2; exit 1; }

avail=$(df -B1G --output=avail /tmp | tail -1 | tr -d ' ')
(( avail >= MIN_LOCAL_GB )) || { echo "error: only ${avail} GB free in /tmp on $(hostname)" >&2; exit 5; }
work=/tmp/lt_${SLURM_JOB_ID:-$$}_$(basename "$out"); rm -rf "$work"; mkdir -p "$work/input"
pid=""
cleanup() { rm -rf "$work"; }
on_walltime() {
  echo "error: walltime nearly reached at $(date -Is); stopping ltr_peel" >&2
  [[ -n $pid ]] && kill -TERM -- -"$pid" 2>/dev/null
  sleep 20; cleanup; exit 9
}
trap cleanup EXIT
trap on_walltime USR1
cd "$work" || exit 1
cp "$genome" input/ || { echo "error: cannot copy genome" >&2; exit 1; }
g=$work/input/$(basename "$genome")

threads=${SLURM_CPUS_ON_NODE:-2}
mem_mb=${SLURM_MEM_PER_NODE:-$(( ${SLURM_MEM_PER_CPU:-1896} * threads ))}
export LP_REAL_BLASTN=$(command -v blastn) LP_BLAST_LOCKDIR=$work/.blastn_slots
export LP_BLAST_MAX=$(awk -v m="$mem_mb" -v t="$threads" -v b="$(stat -c %s "$g")" 'BEGIN {
  per = 1.6 * b / 1e9; if (per < 2) per = 2; n = int((m / 1024 - 4 - 0.4 * t) / per)
  if (n < 1) n = 1; if (n > t) n = t; print n }')
mkdir -p "$LP_BLAST_LOCKDIR"; [[ -n ${BLASTN_CAP_DIR:-} ]] && export PATH=$BLASTN_CAP_DIR:$PATH
echo "start $(date -Is) host=$(hostname) threads=$threads mem=${mem_mb}MB code=$used genome=$genome proteins=$prot prefix=$P args: $* env: $(env | grep -E '^(LTR_PEEL_(TRF|SIMILAR|SEED|XDROP|LTRF|OVL|WEAK)|TESORTER2_)' | tr '\n' ' ')"
setsid /usr/bin/time -v -o time.txt ltr_peel --genome "$g" --proteins "$prot" --threads "$threads" \
  --out_prefix "$P" "$@" > "$out/ltr_peel.log" 2>&1 &
pid=$!
wait "$pid"; rc=$?
nbad=$(tr '\r' '\n' < "$out/ltr_peel.log" | grep -cE 'chunk failed|Disk quota exceeded|No space left')
if [[ $rc -eq 0 && $nbad -gt 0 ]]; then echo "error: ltr_peel exited 0 but logged $nbad skipped chunks or disk errors" >&2; rc=3; fi
{ echo "job=${SLURM_JOB_ID:-local} host=$(hostname) threads=$threads rc=$rc code=$code"
  grep -E 'Elapsed|Maximum resident' time.txt 2>/dev/null | sed 's/^\s*//'
  echo "work_GB=$(du -sBG "$work" | cut -f1) work_files=$(find "$work" -type f | wc -l)"; } > "$out/run_stats.txt"
cat "$out/run_stats.txt"
# final outputs as in the batch, then the working tables as one tar (kept even when the run failed)
shopt -s nullglob
final=( "$P"_all_depth_LTR_cleaned.gff3 "$P"_depth*_clean_ltr.tsv "$P"_depth*_clean_ltr.fa )
(( ${#final[@]} )) && cp "${final[@]}" "$out"/
keep=( "$P"_all_depth_LTR_cleaned.gff3 "$P"_depth*_ltr.tsv "$P"_r*_ltr.tsv "$P"_rejoined.tsv "$P"_reboundary.tsv
       "$P"_strand_recovery.tsv "$P"_all_ltr.tsv "$P"_all_ltr.*_cluster.tsv "$P"_fpcheck.* "$P".detect.json
       "$P"_r*.work/*.scn "$P"_r*.work/*.tsv "$P"_r*.work/*.bed "$P"_r*.work/*.bounded.fa.gz
       "$P"_r*.work/*.intact_for_tesorter.fa.gz "$P"_r*.work/minimap2_pass2/pass2.tsv
       "$P"_r*.work/*.db )   # the .db files hold every protein-model hit, including the sub-threshold ones
(( ${#keep[@]} )) && tar --ignore-failed-read -czf "$out/intermediates.tar.gz" "${keep[@]}" \
  && echo "kept ${#keep[@]} working tables in $out/intermediates.tar.gz ($(du -h "$out/intermediates.tar.gz" | cut -f1))"
# Reclassify the final elements with GyDB (animal Gypsy clades, retroviral genera, Pao) for comparison with the
# REXdb labels in their headers. HMM only (no pass-2). A failure here never fails the run.
if (( ${#final[@]} )); then
  cat "$P"_depth*_clean_ltr.fa > gydb_in.fa
  if PYTHONPATH=$LTR_PEEL_TOOLS_DIR/TEsorter2 PYTHONSAFEPATH=1 python3 -m tesorter2.pipeline gydb_in.fa -d gydb \
       -p "$threads" -dp2 -nolib -o gydb_out --prefix "$P.gydb" > "$out/gydb.log" 2>&1; then
    cp gydb_out/"$P".gydb.cls.tsv gydb_out/"$P".gydb.gydb.dom.tsv "$out"/ || echo "warning: GyDB tables not copied" >&2
  else echo "warning: GyDB reclassification failed (see gydb.log)" >&2; fi
fi
ls > "$out/workdir_listing.txt"
[[ $rc -eq 0 && ${#final[@]} -gt 0 ]] && touch "$out/TEST_DONE"
echo "end $(date -Is) rc=$rc"
exit $rc
