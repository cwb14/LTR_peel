#!/bin/bash
# Score one finished test run against its reference elements and RepeatMasker track.
# Usage: report_run.sh ACC VARIANT [REFTAG]     REFTAG=curated uses the bat's curated-track reference
# Writes results/ACC.VARIANT[.REFTAG]/: scores.tsv (recall by class and age), fate.tsv + fate_summary.txt (step where
# each reference element was lost), cands.tsv.gz (every bounded candidate and its fate), percall.tsv.gz (RepeatMasker
# labels of every final call), evidence_rm.tsv (final calls by admitting evidence x RepeatMasker label of their LTRs).
# PANEL_DIR is the folder that holds out/, results/ and refs/ (default: the parent of this scripts/ folder).
set -euo pipefail
acc=$1; var=$2; tag=${3:-}
S=$(cd "$(dirname "$0")" && pwd); T=${PANEL_DIR:-$(dirname "$S")}; cd "$T"
py=${PYTHON:-python3}
d=out/$acc.$var; P=${acc}_LTRs; R=results/$acc.$var${tag:+.$tag}
[[ -f $d/TEST_DONE ]] || { echo "error: $d not finished" >&2; exit 1; }
if [[ $acc == human_sub ]]; then refs=refs/human_sub.ref_elements.tsv; rm=refs/GCA_009914755.4/GCA_009914755.4.repeatMasker.out.gz
elif [[ $tag == curated ]]; then refs=refs/$acc.curated.ref_elements.tsv; rm=refs/$acc.repeatMasker.out.gz
else refs=refs/$acc.ref_elements.tsv; rm=refs/$acc.repeatModeler.out.gz; fi
[[ -s $refs && -s $rm ]] || { echo "error: no reference set or RepeatMasker track for $acc" >&2; exit 1; }
mkdir -p "$R"
$py "$S/score_refs.py" --gff "$d/${P}_all_depth_LTR_cleaned.gff3" --refs "$refs" --label "$acc.$var" --rm-out "$rm" \
  --depth-tsv "$d/${P}_depth*_clean_ltr.tsv" -o "$R/scores.tsv" --per-call-out "$R/percall.tsv" 2>&1 | tail -3
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "ref_set") c = i; print; next} $c == "strict"' "$refs" > "$R/refs.strict.tsv"
$py "$S/fate.py" --run-dir "$d" --prefix "$P" --refs "$R/refs.strict.tsv" --ref-cols seqid,start,end \
  --ref-ltr-cols ltrL_start,ltrL_end,ltrR_start,ltrR_end --ref-keep rm_class,div_mean --group-by div_mean \
  --group-bins 0,5,10,15,20 --out "$R/fate.tsv" --candidates-out "$R/cands.tsv" > "$R/fate_summary.txt" 2> "$R/fate.log"
$py "$S/evidence_rm.py" "$R/cands.tsv" "$R/percall.tsv" --label "$acc.$var" > "$R/evidence_rm.tsv"
gzip -f "$R/cands.tsv" "$R/percall.tsv"; rm -f "$R/refs.strict.tsv"
echo "== $acc.$var${tag:+ ($tag)}: $(grep -c . "$R/fate.tsv") reference rows; results in $T/$R"
