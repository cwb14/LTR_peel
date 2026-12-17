#!/usr/bin/env bash
# ltr_peel.sh -- the LTR_peel pipeline driver.
#
# Iterative nested LTR-RT detection: every round masks what it found and re-runs,
# so elements nested inside other elements surface one layer at a time.
#
# Usage:
#   ltr_peel --genome genome.fa [genome2.fa ...] [--proteins prot.fa] [--terminate_count 100]
#       [--max-rounds N] [--threads 20] [--out_prefix PREFIX]
#       [--no-sdust] [--detect-args "KEY=VALUE ..."] [--detect-args-from-round N "KEY=VALUE ..."]
#       [--fastltr rescue|all|off] [--keep-intermediates] [--tools-dir DIR]
#
# Notes:
# - Runs Round 1 on the original genome, then masks the ORIGINAL genome each round to build genome_r{N}.fa for next round.
# - Stops when: detected LTR-RTs < terminate_count, max-rounds reached, or ltr_peel.detect exits early
#   (e.g. no LTR-RT candidates found) -- early exits are handled gracefully.
# - After the loop, ltr_peel.reconcile pools all rounds, detects cross-round containment,
#   and writes depth-bucketed {OUT_PREFIX}_depth{N}_ltr.{tsv,fa} files. The raw per-round
#   {OUT_PREFIX}_r{N}_ltr.* files stay until the clean-up (see CLEAN-UP). depth{N} =
#   elements with N layers of LTR-RT nested inside (depth0 = no inner, i.e. "unnested";
#   depth1 = single-nested; etc.).
# - Uses IUPAC ambiguity codes for masking letters; excludes 'V' because far-character uses V.
# - At each next round:
#     scn-max-ret-len, -maxdistltr, -D  += 15000
#     scn-max-int-len                  += 14000
# - Builds temp_ltr_2pass_lib.fa by concatenating *all prior* libraries (r1..rK) and cleaning to A/T/C/G only.
# - Deletes temp_ltr_2pass_lib.fa at end.
# - Rounds 2+ automatically add --exclude-run-char V.
# - LTR callers per 500 kb chunk: LTRharvest and LTR_FINDER, plus FastLTR (--fastltr):
#   by default only on chunks where --ltr-timeout (default 300 s) cut the other two short.
# - The sdust filter (on by default; --no-sdust turns it off) adds a low-complexity
#   gate to every round: right after the LTR callers' merge and before TEsorter2,
#   each full-length candidate is run through sdust and dropped when
#   >= --max-dust-frac of its ACGT bases come back masked. Nested inners arrive
#   IUPAC-masked in the round genome and sdust treats any non-ACGT base as a hard
#   break, so neither the numerator nor the denominator counts them -- the
#   fraction describes the element itself. Filtering here rather than later
#   spares TEsorter2, the TSD pass, and Kmer2LTR the work of classifying
#   satellite arrays.
#
# Extra detection options:
#   --detect-args "KEY=VALUE [KEY2=VALUE2 ...]"
#       Applied to ALL rounds. Boolean flags: KEY=true (e.g. clean=true).
#       Can be specified multiple times.
#
#   --detect-args-from-round N "KEY=VALUE [...]"
#       Applied starting from round N onward. For the same KEY, later from-round
#       values override earlier ones (last-wins per key, per round).
#       Can be specified multiple times.
#
#   Examples:
#     --detect-args "clean=true verbose=true"
#     --detect-args-from-round 2 "clean=true"
#     --detect-args-from-round 1 "tesorter-rule=70-70-80"
#     --detect-args-from-round 3 "tesorter-rule=70-40-80"

# FALSE-POSITIVE (FP) FAMILY CORRECTION (post-detection):
#   High-abundance non-LTR repeats (SINEs, DNA/low-complexity) can seed spurious
#   LTR-RT calls. After reconciliation, this wrapper:
#     (1) concatenates the depth-bucketed FASTAs and strips non-ACGT characters
#         (the reconciler's IUPAC-masked nested inners), leaving only the
#         outermost putative LTR-RT of each element -> {OUT_PREFIX}_all_ltr.fa
#     (2) clusters those with Kmer2LTR (consensus + internal clustering, id 0.75)
#     (3) runs ltr_peel.flag_fp to flag FP families and purge their rows from
#         each depth TSV -> {OUT_PREFIX}_depth{N}_clean_ltr.tsv, then writes the
#         matching FP-purged FASTA -> {OUT_PREFIX}_depth{N}_clean_ltr.fa
#         Unless --no-tandem-filter, the same purge drops calls cut from tandem
#         arrays (rDNA, satellites, tandem segmental duplications): those whose
#         LTR-pair repeat carries on past both termini, judged element by element
#         against the genome -> {RUN}_fpcheck.tandem.tsv. They are not FP
#         families and never count toward the FP fraction below.
#   If the FP fraction exceeds --fp-mask-threshold, ltr_peel.flag_fp hard-masks
#   those repeats in the genome ({OUT_PREFIX}_FP_masked.fa) and the ENTIRE pipeline
#   is automatically re-run on the masked genome. Each attempt runs fully isolated
#   in its own staging directory, so first-run files can never be mistaken for the
#   final outputs; the hidden --dev-keep-fp-rounds flag retains every attempt for
#   debugging. See the "FP-correction orchestrator" section below.

# ANNOTATION ADD-ONS (post FP-correction):
#   (a0) with --strand-recovery, ltr_peel.recover_strand --phase align calls
#        strand for the elements the cascade below cannot reach and writes
#        {OUT_PREFIX}_strand_recovery.tsv; --phase apply then runs after (b) to
#        re-orient the _clean_ depth FASTAs (and tables) to the strand the
#        annotator wrote; the unfiltered ones stay as detection wrote them.
#   (a) ltr_peel.annotate inserts `strand` and `family` columns into every
#       {OUT_PREFIX}_depth{N}_ltr.tsv and _depth{N}_clean_ltr.tsv, between `tsd`
#       and `domains`. Strand is TEsorter2's call, falling back to protein-domain
#       order, then to the minimap2 pass-2 homology target, then to (a0)'s
#       sidecar when it was written; elements with no usable evidence keep '.'.
#       Family is the Kmer2LTR/mmseqs consensus
#       cluster, labelled {OUT_PREFIX}_fam00001 onward.
#   (b) ltr_peel.gff3 pools those tables into
#       {OUT_PREFIX}_all_depth_LTR_cleaned.gff3, and - when round 1 produced a
#       miniprot genic GFF - {OUT_PREFIX}_all_depth_protein_LTR_cleaned.gff3,
#       which additionally carries every miniprot protein alignment. Each
#       element carries its family's clade makeup as family_clades=.

# MULTIPLE GENOMES (shared family nomenclature):
#   --genome accepts several FASTAs. Closely-related species then share one
#   family vocabulary, which is what makes between-species family comparisons
#   meaningful. The pipeline splits into three phases:
#     (1) per genome, sequentially: detection rounds + ltr_peel.reconcile,
#         producing {P_g}_depth{N}_ltr.{tsv,fa} for each genome. This is the
#         detect-only worker, re-exec'd once per genome.
#     (2) pooled, once: every genome's depth FASTAs are concatenated into
#         {RUN}_all_ltr.fa, clustered by a single Kmer2LTR pass, and
#         FP-corrected by ltr_peel.flag_fp -- so family membership and
#         false-positive calls are computed over the union, not per species.
#     (3) split back out, per genome: ltr_peel.annotate and ltr_peel.gff3
#         run once per genome against that one pooled cluster table, so
#         {RUN}_fam00001 denotes the same family in every genome's outputs.
#   Naming: each genome keeps its own <basename>_LTRs prefix; --out_prefix
#   names the shared pool (default 'merged'). With a single genome the two are
#   the same thing, so nothing about single-genome runs changes.
#   Sequence IDs must be unique across genomes -- pooled clustering keys
#   elements on 'chrom:start-end', so a shared seqid would cross-assign
#   families and cross-purge real elements. Checked before any work starts.
#   Adding a genome later: with --keep-intermediates, each finished genome
#   gets a {P_g}.detect.json record (ltr_peel.record). Re-running in the same
#   directory with more genomes reuses every genome whose record still
#   matches -- same genome, same detection settings -- and detects only the
#   rest; phases (2) and (3) then re-run over all of them. A record that no
#   longer matches stops the run; --redetect ignores the records. A reused
#   genome is never FP-masked or re-detected: its _clean_ tables are rebuilt
#   from the new pooled call.

# CLEAN-UP (end of a successful run):
#   ltr_peel.cleanup removes the working files named after each genome's
#   prefix and the run prefix -- round tables and work dirs, unfiltered depth
#   tables, pooled cluster tables, FP logs, sidecars, the reuse record -- and
#   the default tools dir when this run made it and it holds only the helpers
#   fetched there, leaving per genome the GFF3, the _clean_ depth tables and
#   FASTAs, and the plots; then it prints where they are. Never removed: the
#   inputs; a tools dir the user named (--tools-dir or LTR_PEEL_TOOLS_DIR) or
#   one already there; anything after a failure; and anything when a step that
#   may fail without stopping the run (strand recovery, re-boundarying,
#   plotting) failed, so it can be redone. --keep-intermediates keeps
#   everything and writes the reuse records.

set -euo pipefail

# Print the exact command for reproducibility. LTR_PEEL_ARGV0 is set by the
# console script so this echoes `ltr_peel ...` rather than the site-packages
# path of this file.
# A help request, or no arguments at all, prints only the help.
_show_command=true
(( $# == 0 )) && _show_command=false
for _a in "$@"; do
  case "$_a" in -h|--help|--help-all) _show_command=false;; esac
done
if [[ "$_show_command" == true ]]; then
  echo "Command: ${LTR_PEEL_ARGV0:-$0} $*"
  echo ""
fi

WRAPPER_START=$SECONDS

# Without this a step that is killed takes its last log lines with it.
export PYTHONUNBUFFERED=1

# plots.sh is a sibling inside the package, not something the user points at.
SELF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Capture the original argv up-front (before parsing consumes it) so the
# FP-correction orchestrator can re-invoke this script as a worker on a masked
# genome without having to reconstruct every flag.
ORIG_ARGS=( "$@" )

# ----------------------------
# Defaults
# ----------------------------
declare -a GENOMES=()
GENOME=""          # GENOMES[0]; the worker only ever sees one genome
N_GENOMES=0
RUN_PREFIX=""      # names the shared family namespace + merged artifacts
PROTEINS=""
PRESET=default             # --preset default|animal
FAMILY_TEST=""             # --family-test clades|support; empty = the preset's
TERMINATE_COUNT=100
MAX_ROUNDS_OVERRIDE=""   # empty = use IUPAC_SEQ length (10)
THREADS=20
OUT_PREFIX=""
RUN_TRF=true
FASTLTR_MODE=""            # --fastltr rescue|all|off: the third LTR caller; empty = the preset's
FASTLTR_ARGS=""            # --fastltr-args: passed through; empty = detect's default
RUN_SDUST=true
LTR_TIMEOUT=300            # --ltr-timeout: seconds per chunk and LTR caller; 0 = no cap
SDUST_ARGS="-w 64 -t 15"
MAX_DUST_FRAC="0.55"
RUN_TANDEM=true
MUTATION_RATE="3e-8"
KEEP_WEAK_HMM_PASS2=false
PASS2_ALIGNER="minimap2"
RUN_PLOTS=true

# Strand recovery (post-processing). Off by default (empty): on large genomes it takes
# about as long as detection and reaches few elements. --strand-recovery MODE turns it on.
STRAND_RECOVERY=""
STRAND_RECOVERY_PPT=true

# Family-guided re-boundarying of truncated calls (post-processing)
REBOUNDARY=true

# FP-family correction (post-detection Kmer2LTR stage)
FP_MASK_THRESHOLD="0.10"   # user-tunable: FP-element fraction above which the
                           # genome is hard-masked and the pipeline auto-re-runs
DEV_KEEP_FP_ROUNDS=false   # hidden dev flag: keep every FP-round staging dir
MAX_FP_ROUNDS=10           # hidden safety cap on automatic FP-masking re-runs
                           # (overridable via --dev-max-fp-rounds)

# Exit statuses beside 0 (complete) and 1 (error, no results).
EXIT_INCOMPLETE=4          # results written, but a step failed and some are missing
EXIT_NOTHING_FOUND=10      # searched cleanly and found no LTR-RT; ltr_peel.detect uses
                           # the same status for a round (EXIT_NO_CANDIDATES)

# Reuse of genomes an earlier run in this directory already detected
REDETECT=false             # --redetect: ignore every <prefix>.detect.json
declare -a FROZEN=()       # per genome: true = reused, not detected by this run

# End-of-run clean-up. Reuse reads the working files, so records are only
# written when they are kept.
KEEP_INTERMEDIATES=false   # --keep-intermediates: keep every working file
# A tools dir the user named (--tools-dir, or LTR_PEEL_TOOLS_DIR as the container
# sets it) is theirs and is never removed; the default one in the run folder is,
# but only when this run made it.
USER_TOOLS_DIR=false
[[ -n "${LTR_PEEL_TOOLS_DIR:-}" ]] && USER_TOOLS_DIR=true
TOOLS_DIR_ARG=""           # --tools-dir as given; resolved after parsing
FAILED_STEPS="${_LTR_PEEL_FAILED_STEPS:-}"   # set by the orchestrator: where note_failed_step writes

# Storage for extra ltr_peel.detect arg directives
# Each entry is tab-separated: "FROMROUND\tKEY\tVALUE\tIS_BOOL"
declare -a EXTRA_ARG_DIRECTIVES=()

# ----------------------------
# Helpers
# ----------------------------
die() { echo "ERROR: $*" >&2; exit 1; }

# True inside Apptainer/Singularity or Docker. Only ever consulted to decide how
# much to explain in an error message; nothing about a run depends on it.
in_container() {
  [[ -n "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] && return 0
  [[ -e /.singularity.d || -e /.dockerenv ]] && return 0
  return 1
}

# A missing input inside a container usually is not a missing file. It is a
# directory that was never mounted, and "Genome not found: hg38.fa" sends people
# hunting for the wrong problem -- most often after Apptainer failed to follow a
# symlinked working directory, gave up, and left the run in $HOME.
die_missing_input() {
  local path="$1" label="$2" dir=""
  in_container || die "$label not found: $path"

  [[ "$path" == /* ]] && dir="$(dirname -- "$path")"

  {
    echo "ERROR: $label not found: $path"
    echo ""
    echo "This is a container, and it only sees directories that were mounted into"
    echo "it -- a file can exist on your machine and still be invisible in here."
    echo "The working directory inside the container is: $PWD"
    echo ""
    if [[ -n "$dir" ]]; then
      echo "Mount the directory that holds it and run again:"
      echo ""
      echo "    apptainer exec -B $dir ltr_peel.sif ltr_peel ..."
    else
      echo "If you reached this directory through a symbolic link -- usual when home"
      echo "directories point at /scratch or /data -- resolve it and run again:"
      echo ""
      echo "    cd -P ."
      echo ""
      echo "Otherwise mount the directory that holds your files:"
      echo ""
      echo "    apptainer exec -B /path/to/your/data ltr_peel.sif ltr_peel ..."
    fi
    echo ""
    echo "Or let the launcher work the mounts out for you, once:"
    echo ""
    echo "    apptainer exec ltr_peel.sif cat /opt/ltr_peel/bin/ltr_peel-container > ltr_peel"
    echo "    chmod +x ltr_peel"
    echo "    ./ltr_peel --genome your_genome.fa --threads 20"
  } >&2
  exit 1
}

# Both help pages go to stdout when asked for (so `ltr_peel --help | less`
# works) and to stderr when the user gave no arguments at all.
usage_short() {
  cat <<'USAGE_EOF'
LTR_peel: find intact LTR retrotransposons, including old and nested ones.

Usage:
  ltr_peel --genome genome.fa [--proteins related.pep.fa] [--threads 20]

Main options:
  --genome FASTA [FASTA ...]  Genome(s), plain or .gz. Several genomes share
                              one set of family names.
  --proteins FASTA            Proteins of any related species. Optional but
                              recommended: keeps genes from being called.
  --preset animal             Settings for animal genomes (default: plants).
  --threads N                 CPU threads (default 20).
  --mutation-rate R           Substitutions/site/year, used for insertion
                              ages (default 3e-8, a plant rate).
  --out_prefix NAME           Name for the outputs (default <genome>_LTRs).
  --keep-intermediates        Keep every working file (needed to add a
                              genome to this run later).

Example (A. thaliana chr2 from the repo's tests/data, 5-7 min):
  ltr_peel --genome Athal_tair10_chr2.fa.gz --proteins Athal.pep.gz

Results, in the current folder:
  <prefix>_all_depth_LTR_cleaned.gff3  all elements, for a genome browser
  <prefix>_depth<N>_clean_ltr.tsv/.fa  elements with N layers nested inside
  <prefix>_plots/                      open *_TEGV.html in a web browser

Time at 16 threads: ~25 min for 100-400 Mb; 2.6 h for 1.1 Gb; 7 h for 2 Gb.
Plots add up to a fifth (--no-plots skips them).

All options:  ltr_peel --help-all
Guide:        https://github.com/cwb14/LTR_peel
USAGE_EOF
}

usage_all() {
  cat <<'USAGE_EOF'
Usage:
  ltr_peel --genome genome.fa [--proteins related.pep.fa] [--threads 20]

Every option is optional except --genome. Defaults are what most users want.

Input and output
  --genome FASTA [FASTA ...]
        Genome(s), plain or .gz. With 2+ genomes each is detected on its own,
        then all elements are pooled so family names match across genomes.
        Sequence IDs must be unique across genomes (checked first).
  --proteins FASTA
        Proteins of any related species, one file shared by all genomes.
        Keeps genes from being called as elements.
  --out_prefix NAME
        One genome: prefix of every output (default <genome>_LTRs), which
        also names the families. 2+ genomes: name of the shared pool (default
        'merged'); each genome keeps its own <genome>_LTRs prefix.
  --preset default|animal
        animal: for genomes with retroviruses, many non-LTR repeats and long
        satellites. Also masks tandem arrays with units up to 2 kb, runs
        FastLTR on every chunk, keeps more of LTRharvest's overlapping
        candidates, takes only LTR proteins and LTR elements as evidence, and
        uses --family-test support. Options given as well win. Set
        --mutation-rate too.
  --threads N
        CPU threads (default 20).
  --mutation-rate R
        Substitutions per site per year, used for insertion ages in the
        k2p_time column (default 3e-8, a plant rate).
  --keep-intermediates
        Keep every working file. Adding a genome to this run later, or
        re-plotting with ltr_peel-plots, needs it. Default: a successful
        run keeps only the GFF3, the _clean_ tables and FASTAs, the plots.
  --tools-dir DIR
        Where helper tools are fetched and built. Reused by later runs and
        never removed. Default: <genome>_tools in the run folder
        (merged_tools for several genomes, NAME_tools with --out_prefix
        NAME), removed at the end only if this run created it. Fill it
        once with internet for offline use.
  --redetect
        Detect every genome again, ignoring records from an earlier run and
        whatever an interrupted one left.

  An interrupted run continues where it stopped when the same command is run
  again in the same folder. Exit status: 0 complete; 4 finished, but a step
  failed and results are missing (run again to repeat it); 10 no LTR-RT in the
  genome; 1 error, no results.

Nested search
  --max-rounds N
        Most rounds to run (default up to 10). 1 = non-nested only, 2 = one
        level of nesting, and so on.
  --terminate_count N
        Stop when a round finds fewer than N LTR-RTs (default 100).

Finding candidates
  --ltr-timeout N
        Seconds each caller may spend on one chunk; 0 = no cap (default 300).
  --fastltr MODE
        Third caller, copes with satellite and rDNA arrays. rescue (default)
        = only chunks the others were cut short on; all = every chunk, more
        elements, lower precision; off.
  --no-fastltr
        Same as --fastltr off.
  --fastltr-args "ARGS"
        Arguments for FastLTR (default '-d100 -D20000 -w8').
  --no-trf
        Skip TRF tandem-repeat masking (default: on).
  --no-sdust
        Keep candidates made mostly of low-complexity sequence (default:
        sdust drops them).
  --sdust-args "ARGS"
        Arguments for sdust (default '-w 64 -t 15').
  --max-dust-frac F
        Drop a candidate when this fraction of its bases is low-complexity
        (default 0.55; raise toward 0.80 for AT-rich or fungal genomes).

Removing false positives
  --no-tandem-filter
        Keep calls cut from tandem arrays (rDNA, satellites) in the _clean_
        outputs. Default: they are removed with the false-positive families.
  --family-test clades|support
        When a family of 10+ elements is real. clades (default): its members
        share a named clade or an internal region. support (animal preset):
        also when 30% of them have a target-site duplication, or 30% a protein
        domain, as retroviruses have no named clades.
  --fp-mask-threshold F
        If more than this fraction of elements are false positives, mask them
        and re-run everything on the masked genome (default 0.10).
  --keep-weak-hmm-pass2-matches
        Keep pass-2 matches whose target has protein hits but no clade
        (default: dropped).
  --pass2-aligner minimap2|blast
        Aligner for the second TEsorter pass (default minimap2).

Finishing
  --no-reboundary
        Do not re-bound calls whose ends lack a target-site duplication
        (default: on; needs blastn). For a finished run use
        ltr_peel-reboundary --posthoc.
  --strand-recovery MODE
        Give a strand to elements the usual steps leave unstranded. MODE:
        conservative, balanced, sensitive or off (default). Slow on large
        genomes (about as long as detection). Needs blast+; balanced and
        sensitive also need minimap2.
  --no-strand-recovery-ppt
        With --strand-recovery, skip the polypurine-tract fallback for loci
        homology cannot reach (default: on).

Output extras
  --no-plots
        Skip the plots (default: structure PDFs, summary PDF, TEGV HTML in
        <prefix>_plots/).

Advanced
  --detect-args "KEY=VALUE ..."
        Pass extra options to ltr_peel.detect in every round, e.g.
        --detect-args "tesorter-rule=70-70-80".
  --detect-args-from-round N "KEY=VALUE ..."
        The same from round N onward, e.g.
        --detect-args-from-round 3 "tesorter-rule=70-40-80".

What each stage does and every output file: docs/outputs.md
Guide: https://github.com/cwb14/LTR_peel
USAGE_EOF
}

count_fasta_headers() {
  local fa="$1"
  if [[ ! -s "$fa" ]]; then
    echo 0
    return
  fi
  grep -c '^>' "$fa" || true
}

clean_and_concat_libs() {
  local out="$1"; shift
  local tmpcat
  tmpcat="$(mktemp "./${OUT_PREFIX}.libs.XXXXXX")"
  cat "$@" > "$tmpcat"
  awk '/^>/ {printf("\n%s\n",$0);next;} {printf("%s",$0);} END {printf("\n");}' "$tmpcat" \
    | sed '/^>/! s/[^ATCGatcg]//g' > "$out"
  rm -f "$tmpcat" "$out".*            # an index beside it would describe the old contents
}

# Parse a space-separated "KEY=VALUE ..." string and append directives for from_round.
parse_kv_string() {
  local from_round="$1"
  local kv_str="$2"
  local pair key val is_bool

  for pair in $kv_str; do
    if [[ "$pair" != *"="* ]]; then
      die "Bad key-value entry '${pair}': must be KEY=VALUE or KEY=true (use --help)"
    fi
    key="${pair%%=*}"
    val="${pair#*=}"
    is_bool=0
    if [[ "$val" == "true" ]]; then
      is_bool=1
      val=""
    fi
    # Tab-separated: FROMROUND TAB KEY TAB VALUE TAB IS_BOOL
    EXTRA_ARG_DIRECTIVES+=( "$(printf '%s\t%s\t%s\t%s' "$from_round" "$key" "$val" "$is_bool")" )
  done
}

# Build the extra ltr_peel.detect args for a given round.
# Reads EXTRA_ARG_DIRECTIVES; writes result into the array named by $2 (nameref).
# For the same KEY, the directive with the highest from_round that is <= round wins.
build_extra_args_for_round() {
  local round="$1"
  local -n _out_arr="$2"
  _out_arr=()

  # For each key, track best (highest applicable from_round) val and is_bool
  declare -A best_from=()
  declare -A best_val=()
  declare -A best_bool=()
  declare -a key_order=()

  local from_round key val is_bool
  for directive in "${EXTRA_ARG_DIRECTIVES[@]}"; do
    from_round="$(printf '%s' "$directive" | cut -f1)"
    key="$(printf '%s' "$directive" | cut -f2)"
    val="$(printf '%s' "$directive" | cut -f3)"
    is_bool="$(printf '%s' "$directive" | cut -f4)"

    if [[ "$round" -ge "$from_round" ]]; then
      if [[ -z "${best_from[$key]+_}" ]]; then
        key_order+=("$key")
        best_from["$key"]="$from_round"
        best_val["$key"]="$val"
        best_bool["$key"]="$is_bool"
      elif [[ "$from_round" -ge "${best_from[$key]}" ]]; then
        best_from["$key"]="$from_round"
        best_val["$key"]="$val"
        best_bool["$key"]="$is_bool"
      fi
    fi
  done

  for key in "${key_order[@]}"; do
    if [[ "${best_bool[$key]}" == "1" ]]; then
      _out_arr+=( "--${key}" )
    else
      _out_arr+=( "--${key}" "${best_val[$key]}" )
    fi
  done
}

# Genome prefix = basename minus a trailing .gz and one FASTA extension.
# e.g. Athal_tair10_chr2.fa.gz -> Athal_tair10_chr2
genome_prefix_of() {
  local b
  b="$(basename "$1")"
  b="${b%.gz}"
  b="${b%.*}"
  [[ -n "$b" ]] || die "Could not derive a genome prefix from: $1"
  printf '%s' "$b"
}

# Two genomes whose basenames collapse to the same prefix would overwrite each
# other's outputs in the shared staging directory.
check_unique_basenames() {
  local -A seen=()
  local i p
  for i in "${!OUT_PREFIXES[@]}"; do
    p="${OUT_PREFIXES[$i]}"
    if [[ -n "${seen[$p]+_}" ]]; then
      die "Two genomes derive the same output prefix '${p}':
    ${GENOMES[${seen[$p]}]}
    ${GENOMES[$i]}
  Rename one input file so the basenames differ."
    fi
    seen["$p"]=$i
  done
}

# A seqid shared by two genomes is a correctness hazard, not a cosmetic one:
# ltr_peel.flag_fp purges by bare 'chrom:start-end', so one species' false
# positives would delete the other species' real elements, and ltr_peel.annotate's
# by_coord fallback would silently drop the ambiguous coordinates.
check_unique_seqids() {
  local pairs dupes id i
  pairs="$(mktemp "./${RUN_PREFIX}.seqids.XXXXXX")"
  echo "Checking seqid uniqueness across ${N_GENOMES} genomes..."
  for i in "${!GENOMES[@]}"; do
    gzip -cdf "${GENOMES[$i]}" \
      | awk -v tag="${OUT_PREFIXES[$i]}" \
            '/^>/ { split(substr($0,2), a, /[ \t]/); print a[1] "\t" tag }'
  done | LC_ALL=C sort -u > "$pairs"

  dupes="$(cut -f1 "$pairs" | LC_ALL=C uniq -d)"
  if [[ -n "$dupes" ]]; then
    echo "" >&2
    echo "ERROR: these sequence IDs appear in more than one genome:" >&2
    while IFS= read -r id; do
      [[ -z "$id" ]] && continue
      printf '  %-30s %s\n' "$id" \
        "$(awk -F'\t' -v k="$id" '$1==k {printf "%s ", $2}' "$pairs")" >&2
    done <<< "$(printf '%s\n' "$dupes" | head -20)"
    (( $(printf '%s\n' "$dupes" | wc -l) > 20 )) && echo "  ... (truncated)" >&2
    cat >&2 <<'FIXEOF'

Pooled clustering keys elements on 'chrom:start-end', so shared IDs would
cross-assign families AND cross-purge real elements between genomes.

Rename one genome's sequences before re-running, e.g.:
  seqkit replace -p '^' -r 'Aly_' in.fa > out.fa
  awk '/^>/{sub(/^>/,">Aly_")}1' in.fa > out.fa
FIXEOF
    rm -f "$pairs"
    exit 1
  fi
  rm -f "$pairs"
  echo "  seqids unique across all genomes."
}

# Resolve a file or directory to an absolute path (no realpath dependency).
abspath() {
  local p="$1"
  if [[ -d "$p" ]]; then
    (cd "$p" && pwd)
  else
    echo "$(cd "$(dirname "$p")" && pwd)/$(basename "$p")"
  fi
}

# ----------------------------
# FP-correction orchestrator helpers
# ----------------------------
# Ensure the Kmer2LTR clone used by the FP stage is available. ltr_peel.detect
# normally clones it into TOOLS_DIR during the rounds; clone defensively if the
# rounds produced nothing or the layout ever changes. The resolver is the same
# one ltr_peel.detect uses, so a console-script install, an already-cloned
# checkout, and a fresh clone all resolve the same way here.
ensure_kmer2ltr_dir() {
  "$PY" -c 'import sys; from ltr_peel.kmer2ltr import resolve; resolve(sys.argv[1])' "$TOOLS_DIR" \
    || die "Kmer2LTR is not available for ${TOOLS_DIR} (see the error above)."
}

# Move (default) or copy (--dev-keep-fp-rounds) the final attempt's outputs into
# the user's working directory, dropping the isolation scaffolding and the
# FP-masked trigger file (never a final output). A same-named output from a prior
# run in the destination is removed first so directory moves overwrite cleanly.
promote_fp_outputs() {
  local src="$1" dst="$2" e name p i
  for p in "${OUT_PREFIXES[@]}"; do
    rm -f "${src}/${p}.input_genome.fa"* 2>/dev/null || true
    rm -f "${src}/${p}_FP_masked.fa" 2>/dev/null || true
  done

  shopt -s nullglob
  local entries=( "${src}"/* )
  shopt -u nullglob
  for e in "${entries[@]}"; do
    name="$(basename "$e")"
    # A reused genome's round tables and work dirs are read, never rewritten, so
    # the originals stay put rather than being replaced by their staged copies.
    for i in "${!OUT_PREFIXES[@]}"; do
      [[ "${FROZEN[$i]}" == true && "$name" == "${OUT_PREFIXES[$i]}"_r[0-9]* ]] && continue 2
    done
    rm -rf "${dst:?}/${name}"
    if [[ "$DEV_KEEP_FP_ROUNDS" == true || "$results_incomplete" == true ]]; then
      cp -a "$e" "${dst}/"
    else
      mv "$e" "${dst}/"
    fi
  done
}

# ----------------------------
# Merged stage: pooling, clustering, FP correction, annotation, GFF3
# ----------------------------
# Collect a genome's depth tables, excluding the FP-cleaned variants that the
# merged stage itself produces ({p}_depth*_ltr.tsv would otherwise also match
# {p}_depth0_clean_ltr.tsv). Today that only stays safe because every attempt
# starts in a fresh directory; carry-forward breaks that assumption.
depth_tables_for() {
  local prefix="$1" kind="$2"
  local -n _dt_out="$3"
  local f
  _dt_out=()
  shopt -s nullglob
  for f in "${prefix}"_depth*_ltr."${kind}"; do
    [[ "$f" == *_clean_ltr."${kind}" ]] && continue
    _dt_out+=( "$f" )
  done
  shopt -u nullglob
}

# The merged stage needs Kmer2LTR. Reuse a per-genome clone if the detection
# workers left a complete one behind, else clone into a run-level dir.
resolve_merged_tools_dir() {
  local p
  # A pre-built tools directory (the container bakes one in) wins outright:
  # nothing needs cloning, and it lives outside the per-attempt staging dir.
  if [[ -n "${LTR_PEEL_TOOLS_DIR:-}" ]]; then
    TOOLS_DIR="$LTR_PEEL_TOOLS_DIR"
    return
  fi
  for p in "${OUT_PREFIXES[@]}"; do
    if [[ -f "./${p}_tools/Kmer2LTR/src/kmer2ltr/cli.py" ]]; then
      TOOLS_DIR="./${p}_tools"
      return
    fi
  done
  TOOLS_DIR="./${RUN_PREFIX}_tools"
}

# One pooled ltr_peel.flag_fp call: --domains-tsv takes nargs="+", so a
# single call writes every genome's _clean_ltr.tsv. Stage C (masking) is per
# genome, but its gate -- the FP fraction -- is computed from the cluster tables
# alone (frac = fp_fraction(len(fp_members), len(member2rep))) and is therefore
# identical for every genome. So parse the fraction from this first call and
# only make the remaining per-genome masking calls when it actually exceeded
# the threshold; below the threshold ltr_peel.flag_fp returns before the
# expensive mmseqs step anyway.
run_fp_stage() {
  local cons="$1" int="$2" cons_fa="$3"; shift 3
  local -a dtsvs=( "$@" )
  local -a maskable=() mask_opts=() tandem_opts=() support_opts=()
  [[ "$FAMILY_TEST" == support ]] && support_opts=( --support-tsv "${dtsvs[@]}" )
  local i p frac log rc=0

  # A reused genome's detection is final: it shares the pooled call (its
  # _clean_ tables are rebuilt from it) but is never masked for a re-run.
  for i in "${!OUT_PREFIXES[@]}"; do
    [[ "${FROZEN[$i]:-false}" == true ]] || maskable+=( "${OUT_PREFIXES[$i]}" )
  done
  if (( ${#maskable[@]} > 0 )); then
    log="${maskable[0]}_fpcheck.log"
    mask_opts=( --genome "${maskable[0]}.input_genome.fa"
                --masked-out "${maskable[0]}_FP_masked.fa" )
  else
    log="${RUN_PREFIX}_fpcheck.log"
  fi

  # Tandem-array calls are judged against the ORIGINAL genomes, as for strand
  # recovery: from FP attempt 2 onward the staged input is the hard-masked FASTA.
  if [[ "$RUN_TANDEM" == true ]]; then
    tandem_opts=( --tandem-genome )
    for i in "${!OUT_PREFIXES[@]}"; do
      tandem_opts+=( "${abs_genomes[$i]:-${OUT_PREFIXES[$i]}.input_genome.fa}" )
    done
  fi

  # stderr is teed to $log via an fd swap, NOT process substitution: bash does
  # not wait for >(...) to finish, so the log would still be empty when the
  # fraction is parsed out of it a moment later. A pipeline is waited on.
  set -x
  { "${FLAG_FP[@]}" \
      --consensus-cluster "$cons" \
      --internal-cluster "$int" \
      --ltr-fasta "$cons_fa" \
      --domains-tsv "${dtsvs[@]}" \
      -o "${RUN_PREFIX}_fpcheck" \
      "${mask_opts[@]}" \
      "${tandem_opts[@]}" \
      "${support_opts[@]}" \
      --threads "$THREADS" \
      --fp-mask-threshold "$FP_MASK_THRESHOLD" \
      2>&1 1>&3 | tee "$log" >&2; } 3>&1 || rc=$?
  set +x
  # Exit 2 with [ACTION REQUIRED] is ltr_peel.flag_fp asking for a genome to
  # mask; with every genome reused there is none to give it.
  if (( rc != 0 )) && ! { (( rc == 2 && ${#maskable[@]} == 0 )) \
                          && grep -q 'ACTION REQUIRED' "$log"; }; then
    die "ltr_peel.flag_fp failed (exit ${rc}); see ${log}"
  fi

  frac="$(sed -n 's/^\[INFO\] FP fraction: [0-9]*\/[0-9]* = \([0-9.]*\).*/\1/p' "$log" | tail -1)"
  if [[ -z "$frac" ]] || ! awk -v f="$frac" -v t="$FP_MASK_THRESHOLD" \
        'BEGIN{exit !(f>t)}'; then
    echo "FP fraction within --fp-mask-threshold (${FP_MASK_THRESHOLD}); no masking."
    return 0
  fi

  if (( ${#maskable[@]} == N_GENOMES )); then
    echo "FP fraction ${frac} exceeded ${FP_MASK_THRESHOLD}; masking each genome."
  else
    echo "WARNING: FP fraction ${frac} exceeded ${FP_MASK_THRESHOLD}. Genomes reused from an" >&2
    echo "  earlier run are not masked or re-detected, only their _clean_ tables rebuilt;" >&2
    echo "  pass --redetect to include them." >&2
  fi
  for p in "${maskable[@]:1}"; do
    set -x
    { "${FLAG_FP[@]}" \
        --consensus-cluster "$cons" \
        --internal-cluster "$int" \
        --ltr-fasta "$cons_fa" \
        -o "${RUN_PREFIX}_fpcheck" \
        --no-plot \
        "${support_opts[@]}" \
        --genome "${p}.input_genome.fa" \
        --masked-out "${p}_FP_masked.fa" \
        --threads "$THREADS" \
        --fp-mask-threshold "$FP_MASK_THRESHOLD" \
        2>&1 1>&3 | tee "${p}_fpcheck.log" >&2; } 3>&1
    set +x
  done
}

# Keep only records whose full header equals a surviving element id (cleaned TSV
# column 1; the reconciler writes depth-FASTA headers as exactly that id).
write_clean_fastas() {
  local dtsv clean_tsv depth_fa clean_fa
  for dtsv in "$@"; do
    clean_tsv="${dtsv%_ltr.tsv}_clean_ltr.tsv"
    depth_fa="${dtsv%_ltr.tsv}_ltr.fa"
    clean_fa="${dtsv%_ltr.tsv}_clean_ltr.fa"
    if [[ ! -s "$clean_tsv" || ! -s "$depth_fa" ]]; then
      echo "WARNING: skipping cleaned FASTA for ${dtsv}: missing ${clean_tsv} or ${depth_fa}" >&2
      continue
    fi
    awk -F'\t' 'NR==FNR { if ($0 !~ /^#/ && NF >= 2) keep[$1] = 1; next }
                /^>/ { p = (substr($0, 2) in keep) } p' \
      "$clean_tsv" "$depth_fa" > "$clean_fa"
    echo "Cleaned FASTA: ${clean_fa} ($(count_fasta_headers "$clean_fa") records)"
  done
}

# A step that may fail without stopping the run notes it here, so the end-of-run
# clean-up keeps the working files that redoing the step needs. A file, not a
# variable: these steps run in a subshell, whose variables never reach the
# orchestrator. It sits in the staging dir, which promotion never empties into
# the results. Never fails itself: a finished run must not die over a note.
note_failed_step() {
  if [[ -n "${FAILED_STEPS:-}" ]]; then
    echo "$1" >> "$FAILED_STEPS" || true
  fi
}

# ----------------------------
# Resuming an interrupted run
# ----------------------------
# Finished steps leave an empty marker file in <attempt>/.progress, written only
# once their outputs are complete:
#   <prefix>.r<N>       round N of that genome, and the masked genome after it
#   <prefix>.detected   every round, and the reconciled depth tables
#   merged              the pooled clustering and the false-positive call
# A run with the same inputs, settings and version picks up at the first step
# without one; any other run starts over (see run_identity).
mark_done() { mkdir -p .progress && : > ".progress/$1"; }
is_done()   { [[ -e ".progress/$1" ]]; }

# What an interrupted run must share with this one to be continued. Size and time
# stand for a file's content: hashing a large genome takes minutes.
run_identity() {
  local -a ri_settings=()
  detection_settings ri_settings
  "$PY" -c 'import ltr_peel; print("ltr_peel", ltr_peel.__version__)'
  printf '%s\n' "${ri_settings[@]}" "tandem=${RUN_TANDEM}" "reboundary=${REBOUNDARY}" \
    "max_fp_rounds=${MAX_FP_ROUNDS}" "family_test=${FAMILY_TEST}" "prefixes=${OUT_PREFIXES[*]}" "run_prefix=${RUN_PREFIX}" \
    "tebinsorter=${TESORTER2_SRC:-}"
  stat -L -c '%n %s %Y' "$@"
}

# Forget an attempt's later steps once an earlier one has to run again.
reset_merged() {
  restore_before_annotation
  rm -f .progress/merged
  local p f
  shopt -s nullglob
  for p in "$RUN_PREFIX" "${OUT_PREFIXES[@]}"; do
    for f in "${p}"_all_ltr.* "${p}"_fpcheck* "${p}"_depth*_clean_ltr.* "${p}"_FP_masked.fa*; do
      rm -rf "$f"
    done
  done
  shopt -u nullglob
}

# The annotation steps rewrite the depth tables in place, so one that was cut off
# cannot simply run again: it starts from a copy taken before the first of them.
snapshot_before_annotation() {
  local p f
  restore_before_annotation
  rm -rf .pre_annotation.part .pre_annotation.used
  mkdir .pre_annotation.part
  shopt -s nullglob
  for p in "${OUT_PREFIXES[@]}"; do
    for f in "${p}"_depth*_ltr.*; do cp -a "$f" .pre_annotation.part/; done
  done
  shopt -u nullglob
  mv .pre_annotation.part .pre_annotation
}

restore_before_annotation() {
  local p
  [[ -d .pre_annotation ]] || return 0
  for p in "${OUT_PREFIXES[@]}"; do
    rm -rf "${p}"_depth*_ltr.* "${p}"_reboundary.* "${p}"_pre_reboundary \
           "${p}"_strand_recovery.work
  done
  cp -a .pre_annotation/. .
  # Renamed first: a half-deleted copy must never be restored from.
  rm -rf .pre_annotation.used
  mv .pre_annotation .pre_annotation.used
  rm -rf .pre_annotation.used
}

# Every genome reads the one pooled cluster table and labels families from
# RUN_PREFIX, so the family column is directly comparable across species.
# --prefix still drives everything per-genome: TEsorter tables, PAFs,
# {prefix}_LTRRT_00001 ids, miniprot GFF discovery, output GFF3 names.
run_annotation_stage() {
  local p
  local -a fam_opts=() annot_tsvs=()
  # Resolve the pooled cluster table from the filesystem rather than a variable:
  # the orchestrator calls this in a different subshell from run_merged_stage,
  # so anything set there is already gone. Missing table -> no override, and
  # both scripts fall back to their own per-prefix glob.
  shopt -s nullglob
  local -a merged_cons=( "${RUN_PREFIX}"_all_ltr.consensus_id*_cluster.tsv )
  shopt -u nullglob
  if (( ${#merged_cons[@]} == 1 )); then
    fam_opts=( --consensus-cluster "${merged_cons[0]}"
               --family-prefix "$RUN_PREFIX" )
  elif (( ${#merged_cons[@]} > 1 )); then
    die "Expected exactly 1 pooled consensus cluster TSV, found ${#merged_cons[@]}"
  fi

  local -a rec_opts=() rec_align=()
  local i recovery_genome sidecar
  for i in "${!OUT_PREFIXES[@]}"; do
    p="${OUT_PREFIXES[$i]}"
    depth_tables_for "$p" tsv annot_tsvs
    if (( ${#annot_tsvs[@]} == 0 )); then
      echo "WARNING: no ${p}_depth<N>_ltr.tsv present; skipping the" >&2
      echo "strand/family annotation and GFF3 stages for ${p}." >&2
      note_failed_step "annotation (${p} has no depth tables)"
      continue
    fi

    # Strand recovery, phase 1: call strand for what the cascade cannot reach and
    # publish the sidecar the annotator reads as its fourth tier. The sidecar is
    # passed by path, never globbed, so one left behind by an earlier recovered
    # run cannot re-strand this one.
    rec_opts=()
    if [[ -n "$STRAND_RECOVERY" && "${FROZEN[$i]:-false}" == true ]]; then
      # A reused genome keeps the calls it was detected with. They are drawn
      # from its own raw elements, which the new pool does not change.
      if [[ -s "${p}_strand_recovery.tsv" ]]; then
        rec_opts=( --recovered-strands "${p}_strand_recovery.tsv" )
      fi
    elif [[ -n "$STRAND_RECOVERY" ]]; then
      # The ORIGINAL genome, not {p}.input_genome.fa: from FP attempt 2 onward
      # that symlink points at the hard-masked FASTA, and aligning against its
      # N-runs would degrade the very homology signal this stage depends on.
      recovery_genome="${abs_genomes[$i]:-${p}.input_genome.fa}"
      sidecar="${p}_strand_recovery.tsv"
      rec_align=( --phase align --prefix "$p" --indir . --genome "$recovery_genome"
                  --preset "$STRAND_RECOVERY" --threads "$THREADS" )
      [[ "$STRAND_RECOVERY_PPT" == true ]] && rec_align+=( --ppt )
      echo ""
      echo "============================================================"
      echo "Recovering strand for ${p} (--strand-recovery ${STRAND_RECOVERY})..."
      set -x
      if "${RECOVER[@]}" "${rec_align[@]}"; then
        set +x
        rec_opts=( --recovered-strands "$sidecar" )
      else
        set +x
        echo "WARNING: strand recovery failed for ${p}; continuing with the" >&2
        echo "unrecovered strand cascade. Annotation outputs are unaffected." >&2
        note_failed_step "strand recovery (${p})"
        # The stage removes its own working directory on a clean exit; a killed
        # one leaves it, and promotion would move it into the user's results.
        rm -f "$sidecar"
        rm -rf "${p}_strand_recovery.work"
      fi
    fi

    echo ""
    echo "============================================================"
    echo "Annotating ${#annot_tsvs[@]} depth table(s) for ${p} with strand + family..."
    set -x
    "${ANNOTATE[@]}" --prefix "$p" --indir . "${fam_opts[@]}" "${rec_opts[@]}"
    set +x

    if [[ "$REBOUNDARY" == true ]]; then
      # Re-orient now, not after the GFF3: re-boundarying renames the elements
      # the apply phase looks up by name, and the GFF3 reads neither the FASTAs
      # nor the orientation column, so it can come after.
      if (( ${#rec_opts[@]} > 0 )); then
        reorient_recovered "$p"
      fi
      continue
    fi

    echo ""
    echo "============================================================"
    echo "Writing LTR-RT GFF3 for ${p}..."
    set -x
    "${GFF3[@]}" --prefix "$p" --indir . \
      --genome "${p}.input_genome.fa" "${fam_opts[@]}" "${rec_opts[@]}"
    set +x

    # Phase 2: bring the _clean_ depth FASTAs into line with the strand column the
    # annotator just wrote, so a recovered minus element is stored in coding
    # sense exactly like a TEsorter2-called one.
    if (( ${#rec_opts[@]} > 0 )); then
      reorient_recovered "$p"
    fi
  done

  [[ "$REBOUNDARY" == true ]] || return 0
  run_reboundary_stage
  local -a rb_opts=()
  for i in "${!OUT_PREFIXES[@]}"; do
    p="${OUT_PREFIXES[$i]}"
    depth_tables_for "$p" tsv annot_tsvs
    (( ${#annot_tsvs[@]} > 0 )) || continue
    rec_opts=()
    if [[ -n "$STRAND_RECOVERY" && -s "${p}_strand_recovery.tsv" ]]; then
      rec_opts=( --recovered-strands "${p}_strand_recovery.tsv" )
    fi
    rb_opts=()
    if [[ -s "${p}_reboundary.tsv" ]]; then
      rb_opts=( --reboundary-map "${p}_reboundary.tsv" )
    fi
    echo ""
    echo "============================================================"
    echo "Writing LTR-RT GFF3 for ${p}..."
    set -x
    "${GFF3[@]}" --prefix "$p" --indir . \
      --genome "${p}.input_genome.fa" "${fam_opts[@]}" "${rec_opts[@]}" "${rb_opts[@]}"
    set +x
  done
}

reorient_recovered() {
  local p="$1"
  echo ""
  echo "============================================================"
  echo "Re-orienting ${p} _clean_ depth FASTAs to the recovered strand..."
  set -x
  "${RECOVER[@]}" --phase apply --prefix "$p" --indir . || {
    set +x
    echo "WARNING: could not re-orient the _clean_ depth FASTAs for ${p}; the tables" >&2
    echo "and GFF3s still carry the recovered strand." >&2
    note_failed_step "re-orienting to the recovered strand (${p})"
  }
  set +x
}

# Pooled over every genome: the templates (calls whose ends carry an exact TSD)
# come from all of them. After the annotator (it needs the strand, family and
# nesting columns) and before the GFF3 (which must learn the names it changes).
run_reboundary_stage() {
  local i p
  local -a prefixes=() genomes=() cleaned=()
  for i in "${!OUT_PREFIXES[@]}"; do
    p="${OUT_PREFIXES[$i]}"
    shopt -s nullglob
    cleaned=( "${p}"_depth*_clean_ltr.tsv )
    shopt -u nullglob
    (( ${#cleaned[@]} > 0 )) || continue
    prefixes+=( "$p" )
    # The ORIGINAL genome, as for strand recovery: from FP attempt 2 onward the
    # staged input is the hard-masked FASTA.
    genomes+=( "${abs_genomes[$i]:-${p}.input_genome.fa}" )
  done
  if (( ${#prefixes[@]} == 0 )); then
    echo "WARNING: no _clean_ depth tables; skipping re-boundarying." >&2
    return 0
  fi
  resolve_merged_tools_dir
  ensure_kmer2ltr_dir
  echo ""
  echo "============================================================"
  echo "Re-boundarying truncated LTR-RT calls (${#prefixes[@]} genome(s), pooled)..."
  local rc=0
  set -x
  "${REBOUND[@]}" --indir . --prefix "${prefixes[@]}" --genome "${genomes[@]}" \
    --threads "$THREADS" --mutation-rate "$MUTATION_RATE" --tools-dir "$TOOLS_DIR" || rc=$?
  set +x
  if (( rc == 3 )); then
    # an incompatible Kmer2LTR: loud, not a quiet fallback to the calls as detected
    die "re-boundarying (on by default) cannot run with the Kmer2LTR in ${TOOLS_DIR} (see the error above).
  Update Kmer2LTR, or run with --no-reboundary."
  elif (( rc != 0 )); then
    echo "WARNING: re-boundarying failed; the calls are kept as detected." >&2
    note_failed_step "re-boundarying"
    for p in "${prefixes[@]}"; do rm -f "${p}_reboundary.tsv"; done
  fi
}

# Pooled post-detection stage: concatenate every genome's depth FASTAs, cluster
# them once, and FP-correct. Runs with cwd = the attempt's staging dir.
# Annotation is NOT done here -- an attempt is only known to be final after the
# FP logs it writes have been read, so the orchestrator calls
# run_annotation_stage separately once it knows.
run_merged_stage() {
  local all_ltr_fa="${RUN_PREFIX}_all_ltr.fa"
  local p cons_fa
  local -a depth_fas=() depth_tsvs=() dfas=() dtsvs=() pool=()

  # Pool in name order, not --genome order, so the families a set of genomes
  # gets do not depend on the order they were listed or added in.
  mapfile -t pool < <(printf '%s\n' "${OUT_PREFIXES[@]}" | LC_ALL=C sort)
  for p in "${pool[@]}"; do
    depth_tables_for "$p" fa  dfas
    depth_tables_for "$p" tsv dtsvs
    depth_fas+=( "${dfas[@]}" )
    depth_tsvs+=( "${dtsvs[@]}" )
  done

  if (( ${#depth_fas[@]} == 0 )); then
    echo "WARNING: no depth-bucketed FASTA present; skipping the merged stage." >&2
    return 0
  fi

  echo ""
  echo "============================================================"
  echo "Merged stage: ${#depth_fas[@]} depth FASTA(s) from ${N_GENOMES} genome(s)"

  # (1) Pool, stripping non-ACGT -- the reconciler's IUPAC-masked nested inners
  #     -- so only the outermost putative LTR-RT of each element remains.
  cat "${depth_fas[@]}" \
    | awk '/^>/{printf "\n%s\n",$0;next}{gsub(/[^ACGTacgt]/,"");printf "%s",$0}END{print ""}' \
    > "$all_ltr_fa"

  if [[ ! -s "$all_ltr_fa" ]]; then
    # Degenerate (near-impossible) case: nothing to cluster. The primary depth
    # detection already succeeded, so warn and skip the optional FP add-on rather
    # than aborting and discarding good results.
    echo "WARNING: ${all_ltr_fa} is empty after stripping non-ACGT; skipping FP-family correction." >&2
    return 0
  fi

  resolve_merged_tools_dir
  ensure_kmer2ltr_dir

  # (2) One clustering pass over the pooled elements -> the shared family basis.
  # Routed through ltr_peel.kmer2ltr (the same resolve()+run() ltr_peel.detect
  # uses per round) rather than a hardcoded script path, since the console
  # script, an already-cloned checkout, and a fresh clone each land Kmer2LTR
  # somewhere different.
  #
  # The .tsv is load-bearing: Kmer2LTR names the cluster tables after
  # `Path(-o).with_suffix("")`, which strips whatever follows the last dot.
  # An assembly-derived prefix routinely carries one -- GCF_000001735.4_TAIR10.1
  # -- so without an extension of its own to lose, the tables land under a
  # truncated basename that the globs below never see.
  set -x
  "$PY" -c '
import sys
from ltr_peel.kmer2ltr import resolve, run
tools_dir, in_fa, out_tsv, threads, mutation_rate = sys.argv[1:6]
run(resolve(tools_dir), in_fa, out_tsv,
    threads=int(threads), mutation_rate=float(mutation_rate),
    ltr_cluster=True, internal_cluster=True, min_seq_id=0.75, verbose=True)
' "$TOOLS_DIR" "$all_ltr_fa" "${RUN_PREFIX}_all_ltr.tsv" "$THREADS" "$MUTATION_RATE"
  set +x

  # Resolve the produced cluster tables by glob (robust to id-tag formatting);
  # a single --min-seq-id yields exactly one of each.
  shopt -s nullglob
  local -a cons_cluster=( "${RUN_PREFIX}"_all_ltr.consensus_id*_cluster.tsv )
  local -a int_cluster=(  "${RUN_PREFIX}"_all_ltr.internal_id*_cluster.tsv )
  shopt -u nullglob
  cons_fa="${RUN_PREFIX}_all_ltr.consensus.fa"
  (( ${#cons_cluster[@]} == 1 )) || die "Expected exactly 1 consensus cluster TSV, found ${#cons_cluster[@]}"
  (( ${#int_cluster[@]}  == 1 )) || die "Expected exactly 1 internal cluster TSV, found ${#int_cluster[@]}"
  [[ -s "$cons_fa" ]] || die "Missing consensus FASTA: $cons_fa"

  # (3) Flag FP families, purge their rows from every depth TSV, and -- only if
  #     the FP fraction exceeds --fp-mask-threshold -- write each genome's
  #     masked FASTA, which the orchestrator detects to trigger a re-run.
  run_fp_stage "${cons_cluster[0]}" "${int_cluster[0]}" "$cons_fa" \
               "${depth_tsvs[@]}"

  # (4) Emit an FP-cleaned FASTA next to each cleaned TSV.
  write_clean_fastas "${depth_tsvs[@]}"
}

# True when this genome's mask actually changed bases.
# ltr_peel.flag_fp writes --masked-out unconditionally once Stage C starts,
# even when it masks 0 bp. Gating on file existence alone therefore re-runs
# forever on an unchanged genome, burning every FP round before warning "not
# converged". Gate on the bp count it reports instead. An unparseable count
# means re-run, which is the safe direction.
genome_needs_rerun() {
  local prefix="$1" log="$2" bp
  [[ -s "./${prefix}_FP_masked.fa" ]] || return 1
  bp="$(sed -n 's/^\[INFO\] masked \([0-9,]*\) bp.*/\1/p' "$log" 2>/dev/null \
        | tail -1 | tr -d ',')"
  if [[ -z "$bp" ]]; then
    echo "WARNING: could not parse masked bp for ${prefix}; assuming it changed." >&2
    return 0
  fi
  (( bp > 0 ))
}

# Reuse a genome's detection outputs when its input did not change. .work dirs
# are hardlinked (bulk data, never rewritten downstream -- only read by
# ltr_peel.reconcile and the miniprot GFF lookup). Everything else is a real
# copy, because ltr_peel.annotate rewrites the depth TSVs IN PLACE and a hardlink
# there would corrupt the previous attempt's directory. The input symlink is
# re-created per attempt, and _clean_/_FP_masked outputs belong to the attempt
# that produced them, so all three are skipped.
carry_forward_genome() {
  local prev="$1" adir="$2" prefix="$3" e name
  shopt -s nullglob
  local entries=( "${prev}/${prefix}"* )
  shopt -u nullglob
  for e in "${entries[@]}"; do
    name="$(basename "$e")"
    # Skip anything the next attempt regenerates or owns itself. The last three
    # patterns only overlap when --out_prefix makes RUN_PREFIX equal to a
    # genome's own prefix, but a stale cluster table or FP log leaking into the
    # next attempt would be a very quiet way to get wrong families.
    case "$name" in
      "${prefix}.input_genome.fa"*|"${prefix}_FP_masked.fa") continue;;
      *_clean_ltr.*|*_fpcheck*|*_all_ltr.*) continue;;
      # The strand-recovery sidecar describes one attempt's element set, and
      # carrying it into the next would let a stale call re-strand a re-detected
      # genome. The glob covers the stage's working directory as well, which a
      # killed run can leave behind and which ends in '.work' like the ones
      # above that ARE carried forward.
      *_strand_recovery.*) continue;;
      # Re-boundarying's sidecar and a post-hoc backup belong to one attempt too.
      *_reboundary.*|*_pre_reboundary) continue;;
    esac
    if [[ -d "$e" && ( "$name" == *.work || "$name" == *_tools ) ]]; then
      cp -al "$e" "${adir}/"
    else
      cp -a "$e" "${adir}/"
    fi
  done
  echo "  reusing detection outputs for ${prefix} (input unchanged)"
}

# Every setting that shapes what detection finds in a genome. A genome is only
# reused when it was detected under exactly these, so one pool never mixes
# settings. Threads, plotting and naming do not change the elements found.
detection_settings() {
  local -n _ds_out="$1"
  local d directives=""
  for d in "${EXTRA_ARG_DIRECTIVES[@]}"; do
    directives+="${d//$'\t'/,};"
  done
  _ds_out=( --setting "max_rounds=${MAX_ROUNDS}"
            --setting "terminate_count=${TERMINATE_COUNT}"
            --setting "trf=${RUN_TRF}"
            --setting "sdust=${RUN_SDUST}"
            --setting "ltr_timeout=${LTR_TIMEOUT}"
            --setting "mutation_rate=${MUTATION_RATE}"
            --setting "keep_weak_hmm_pass2=${KEEP_WEAK_HMM_PASS2}"
            --setting "pass2_aligner=${PASS2_ALIGNER}"
            --setting "detect_args=${directives}"
            --setting "fp_mask_threshold=${FP_MASK_THRESHOLD}"
            --setting "strand_recovery=${STRAND_RECOVERY}"
            --setting "strand_recovery_ppt=${STRAND_RECOVERY_PPT}"
            # reconcile rebuilds hosts a tenant in one LTR split; a genome
            # reconciled before that cannot share a pool with one after it
            --setting "rejoin=1" )
  # Left out at their defaults, so records from before the options existed still match.
  [[ "$PRESET" == default ]] || _ds_out+=( --setting "preset=${PRESET}" )
  if [[ "$RUN_SDUST" == true ]]; then
    _ds_out+=( --setting "sdust_args=${SDUST_ARGS}"
               --setting "max_dust_frac=${MAX_DUST_FRAC}" )
  fi
  # Off is how every genome was detected before FastLTR existed, so a record
  # without the key still matches a run that turns it off -- or that asks for
  # rescue without a cap, where FastLTR never runs.
  if [[ "$FASTLTR_MODE" == all || ( "$FASTLTR_MODE" == rescue && ( "$LTR_TIMEOUT" -gt 0 || "$directives" == *ltr-timeout* ) ) ]]; then
    _ds_out+=( --setting "fastltr=${FASTLTR_MODE}"
               --setting "fastltr_args=${FASTLTR_ARGS}" )
  fi
}

# Decide, before any work, which genomes an earlier run in this directory
# already detected. A matching record means the genome is reused as it stands
# (FROZEN); one that no longer matches stops the run here, not hours in.
plan_reuse() {
  local dir="$1" i p verdict rec name
  local -a settings=() prot=() reused=() fresh=()
  local -A in_run=()
  detection_settings settings
  [[ -n "${abs_proteins:-}" ]] && prot=( --proteins "$abs_proteins" )

  for i in "${!GENOMES[@]}"; do
    p="${OUT_PREFIXES[$i]}"
    in_run["$p"]=1
    FROZEN[$i]=false
    if [[ "$REDETECT" == true ]]; then
      fresh+=( "$p" )
      continue
    fi
    verdict="$("${RECORD[@]}" check --indir "$dir" --prefix "$p" \
                 --genome "${abs_genomes[$i]}" "${prot[@]}" "${settings[@]}")" \
      || die "Cannot reuse ${p}, detected here by an earlier run (see above).
  Re-run with the inputs it was detected from, delete ${p}.detect.json to
  detect just ${p} again, or pass --redetect to detect every genome again."
    if [[ "$verdict" == reuse ]]; then
      FROZEN[$i]=true
      reused+=( "$p" )
    else
      fresh+=( "$p" )
    fi
  done

  if (( ${#reused[@]} > 0 )); then
    echo "  reusing:     ${reused[*]}"
    echo "  detecting:   ${fresh[*]:-(none)}"
  fi

  shopt -s nullglob
  for rec in "${dir}"/*.detect.json; do
    name="$(basename "$rec" .detect.json)"
    if [[ -z "${in_run[$name]+_}" ]]; then
      echo "WARNING: ${name} (detected here earlier) is not in this run, so its family" >&2
      echo "  labels are not comparable with this run's." >&2
    fi
  done
  shopt -u nullglob
}

# Stage a reused genome from the run directory: exactly the files its record
# names. Directories are hardlinked and files copied, as in
# carry_forward_genome and for the same reason.
carry_recorded_genome() {
  local src="$1" adir="$2" prefix="$3" names name
  names="$("${RECORD[@]}" outputs --indir "$src" --prefix "$prefix")" \
    || die "Could not read the detection record for ${prefix} in ${src}"
  while IFS= read -r name; do
    [[ -z "$name" ]] && continue
    if [[ -d "${src}/${name}" ]]; then
      cp -al "${src}/${name}" "${adir}/"
    else
      cp -a "${src}/${name}" "${adir}/"
    fi
  done <<< "$names"
  echo "  reusing ${prefix} (detected by an earlier run)"
}

# Top-level driver. Runs one or more fully-isolated attempts, each in its own
# staging directory. An attempt detects every genome (sequentially, skipping any
# whose input is unchanged), then runs the pooled merged stage over all of them.
# Genomes that ltr_peel.flag_fp actually masked are re-detected on their
# masked FASTA in the next attempt; when none were masked -- or attempts run out
# -- the attempt is final, gets annotated, and is promoted to the user's
# working directory.
run_fp_orchestrator() {
  local final_dir staging abs_self abs_proteins
  final_dir="$PWD"
  abs_self="$(abspath "${BASH_SOURCE[0]}")"
  [[ -n "$PROTEINS" ]] && abs_proteins="$(abspath "$PROTEINS")"

  staging="${final_dir}/${RUN_PREFIX}_FPstaging"

  local attempt=1 final_adir="" prev_adir="" adir rc i p is_final any_rerun
  local -a cur_genome=() reuse=() abs_genomes=()
  for i in "${!GENOMES[@]}"; do
    abs_genomes+=( "$(abspath "${GENOMES[$i]}")" )
    cur_genome+=( "${abs_genomes[$i]}" )
    reuse+=( false )
  done

  echo ""
  echo "############################################################"
  echo "FP-correction orchestrator: up to ${MAX_FP_ROUNDS} attempt(s)"
  echo "  genomes:     ${N_GENOMES}"
  echo "  staging dir: ${staging}"

  # Continue an interrupted run of the same command; start over for any other.
  local identity
  identity="$(run_identity "${abs_genomes[@]}" ${abs_proteins:+"$abs_proteins"})"
  if [[ "$REDETECT" != true && -f "${staging}/run_identity" \
        && "$(< "${staging}/run_identity")" == "$identity" ]] && results_still_there; then
    echo "Continuing the unfinished run in ${staging} (start over with --redetect)"
    # As decided when the run began: its own records, written near the end, would
    # otherwise make the genomes it detected look like an earlier run's.
    mapfile -t FROZEN < "${staging}/reused"
    [[ ! -e "${staging}/made_tools_dir" ]] || TOOLS_DIR_PREEXISTED=false
  else
    plan_reuse "$final_dir"
    rm -rf "$staging"
    mkdir -p "$staging"
    printf '%s\n' "${FROZEN[@]}" > "${staging}/reused"
    [[ "$TOOLS_DIR_PREEXISTED" == true ]] || : > "${staging}/made_tools_dir"
    # Last: the settings mark the folder as one to continue from.
    printf '%s\n' "$identity" > "${staging}/run_identity.part"
    mv "${staging}/run_identity.part" "${staging}/run_identity"
  fi
  echo "############################################################"
  FAILED_STEPS="${staging}/failed_steps"
  # Set once results started moving to the run folder: holds the final attempt's number.
  local promoting="${staging}/promoting" promoted="${staging}/promoted"
  # Detection missed something, or any step did: the attempts are then kept to repeat it.
  local detection_incomplete=false results_incomplete=false
  if [[ -s "$promoting" ]]; then
    attempt="$(< "$promoting")"
    final_adir="${staging}/round${attempt}"
    mapfile -t cur_genome < "${staging}/final_genomes"
  else
    rm -f "$FAILED_STEPS"             # this run notes its own
  fi

  while [[ -z "$final_adir" ]] && (( attempt <= MAX_FP_ROUNDS )); do
    adir="${staging}/round${attempt}"
    mkdir -p "$adir"

    echo ""
    echo "======================= FP round ${attempt} ======================="
    echo "  work dir:     ${adir}"

    # Later attempts were built from this one, so they go if it was not finished.
    if [[ ! -e "${adir}/.progress/merged" ]]; then
      for (( i=attempt+1; i<=MAX_FP_ROUNDS; i++ )); do rm -rf "${staging}/round${i}"; done
      ( cd "$adir"; reset_merged )
    else
      echo "  finished earlier: detection, clustering and the false-positive call"
    fi

    for i in "${!GENOMES[@]}"; do
      p="${OUT_PREFIXES[$i]}"
      ln -sf "${cur_genome[$i]}" "${adir}/${p}.input_genome.fa"
      [[ -e "${adir}/.progress/${p}.detected" ]] && continue

      if [[ "${FROZEN[$i]}" == true ]]; then
        rm -rf "${adir}/${p}"_*           # a copy that was cut off
        carry_recorded_genome "$final_dir" "$adir" "$p"
        ( cd "$adir"; mark_done "${p}.detected" )
        continue
      fi
      if [[ "${reuse[$i]}" == true && -n "$prev_adir" ]]; then
        rm -rf "${adir}/${p}"_*
        carry_forward_genome "$prev_adir" "$adir" "$p"
        ( cd "$adir"; mark_done "${p}.detected" )
        continue
      fi

      echo "  detecting ${p}: ${cur_genome[$i]}"

      # Replay the original argv, then append overrides so the parser's last-wins
      # semantics pin genome/proteins/out_prefix/script_path to isolated, absolute
      # values. The env var flips the re-exec'd script into worker mode.
      local worker_args=( "${ORIG_ARGS[@]}"
          --genome "${p}.input_genome.fa"
          --out_prefix "$p" )
      [[ -n "${abs_proteins:-}" ]] && worker_args+=( --proteins "$abs_proteins" )

      rc=0
      ( cd "$adir" && _LTR_PEEL_WORKER=1 _LTR_PEEL_FAILED_STEPS="$FAILED_STEPS" bash "$abs_self" "${worker_args[@]}" ) || rc=$?
      if (( rc == EXIT_INCOMPLETE )); then
        detection_incomplete=true; results_incomplete=true
      elif (( rc == EXIT_NOTHING_FOUND )); then
        echo "" >&2
        echo "No LTR-RT was found in '${GENOMES[$i]}'$( (( attempt > 1 )) && echo " once its false positives were masked" ); no results were written." >&2
        (( N_GENOMES == 1 )) || echo "  Run the other genomes without it." >&2
        exit "$EXIT_NOTHING_FOUND"
      elif (( rc != 0 )); then
        die "Detection failed for genome '${GENOMES[$i]}' (prefix ${p}, FP round ${attempt}, exit ${rc}).
  No results were written. The finished steps are kept in ${adir}:
  run the same command again to continue from them."
      fi
    done

    # Annotation is deferred: finality cannot be known until the FP logs exist,
    # and annotating an attempt whose outputs get discarded is pure waste.
    if [[ ! -e "${adir}/.progress/merged" ]]; then
      ( cd "$adir"; run_merged_stage )
      # Left unmarked after an incomplete detection, whose missing part changes the pool.
      [[ "$detection_incomplete" == true ]] || ( cd "$adir"; mark_done merged )
    fi

    any_rerun=false
    for i in "${!GENOMES[@]}"; do
      p="${OUT_PREFIXES[$i]}"
      if [[ "${FROZEN[$i]}" != true ]] \
           && ( cd "$adir" && genome_needs_rerun "$p" "${p}_fpcheck.log" ); then
        reuse[$i]=false; any_rerun=true
        echo "FP round ${attempt}: ${p} was masked -> re-detecting next attempt."
      else
        reuse[$i]=true
      fi
    done

    is_final=false
    if [[ "$any_rerun" == false ]]; then
      echo "FP round ${attempt}: no genome was masked -> final pass."
      is_final=true
    elif (( attempt >= MAX_FP_ROUNDS )); then
      echo "" >&2
      echo "WARNING: FP masking still triggered after ${MAX_FP_ROUNDS} attempt(s); not" >&2
      echo "converged. Promoting the last attempt's cleaned outputs anyway." >&2
      is_final=true
    fi

    if [[ "$is_final" == true ]]; then
      ( cd "$adir"; snapshot_before_annotation; run_annotation_stage )
      [[ -s "$FAILED_STEPS" ]] && results_incomplete=true
      final_adir="$adir"
      break
    fi

    for i in "${!GENOMES[@]}"; do
      p="${OUT_PREFIXES[$i]}"
      if [[ "${reuse[$i]}" == false ]]; then
        cur_genome[$i]="$(abspath "${adir}/${p}_FP_masked.fa")"
      fi
    done
    prev_adir="$adir"
    attempt=$((attempt + 1))
  done

  [[ -n "$final_adir" ]] || die "FP orchestrator produced no final attempt (internal error)"

  if [[ ! -e "$promoted" ]]; then
    install_results
    : > "$promoted"
    # The marker outlives the attempts, so a run stopped while plotting only plots again.
    [[ "$DEV_KEEP_FP_ROUNDS" == true || "$results_incomplete" == true ]] \
      || rm -rf "${staging}"/round*
  fi
  [[ "$results_incomplete" == true ]] && rm -f "$promoted" "$promoting"
  finish_run
}

# False once a run has put its results in the run folder and they were removed since.
results_still_there() {
  local p
  [[ -e "${staging}/promoted" ]] || return 0
  for p in "${OUT_PREFIXES[@]}"; do
    compgen -G "${final_dir}/${p}_depth*_clean_ltr.tsv" > /dev/null || return 1
  done
}

# The rest of run_fp_orchestrator, in two parts that read its variables: put the final
# attempt's outputs in the run folder, then plot, clean up and report.
install_results() {
  local i p

  # Interrupted from here on, a run continues with what is still to be moved. The
  # earlier outputs were cleared by then, and must not be again.
  if [[ ! -s "$promoting" ]]; then
    clear_earlier_results
    if [[ "$results_incomplete" == false ]]; then
      printf '%s\n' "${cur_genome[@]}" > "${staging}/final_genomes"
      echo "$attempt" > "$promoting"
    fi
  fi

  echo ""
  echo "Promoting final outputs: ${final_adir} -> ${final_dir}"
  promote_fp_outputs "$final_adir" "$final_dir"

  # Records last, once every output they list is in place: a run that dies
  # before here leaves no record, and the genome is simply detected again.
  # Only when those outputs are kept: the clean-up below removes them, and a
  # record naming missing files would stop the next run in this folder.
  if [[ "$KEEP_INTERMEDIATES" == true && "$results_incomplete" == false ]]; then
    local -a record_settings=() record_prot=() record_masked=()
    detection_settings record_settings
    [[ -n "${abs_proteins:-}" ]] && record_prot=( --proteins "$abs_proteins" )
    for i in "${!GENOMES[@]}"; do
      [[ "${FROZEN[$i]}" == true ]] && continue
      record_masked=()
      [[ "${cur_genome[$i]}" != "${abs_genomes[$i]}" ]] && record_masked=( --fp-masked )
      "${RECORD[@]}" write --indir "$final_dir" --prefix "${OUT_PREFIXES[$i]}" \
        --genome "${abs_genomes[$i]}" "${record_prot[@]}" "${record_settings[@]}" \
        "${record_masked[@]}" \
        || die "Could not write the detection record for ${OUT_PREFIXES[$i]}"
    done
  fi
}

clear_earlier_results() {
  local i p
  # Only the staging dir's own tools clones are disposable; a pre-built
  # LTR_PEEL_TOOLS_DIR lives elsewhere and is never touched.
  for p in "${OUT_PREFIXES[@]}"; do rm -rf "${final_adir}/${p}_tools"; done
  rm -rf "${final_adir}/${RUN_PREFIX}_tools"

  # A genome detected by this run replaces what an earlier run left for it
  # (ltr_peel.record clear). FP logs describe one pool, so an earlier run's
  # are cleared for everyone.
  rm -f "${final_dir}/${RUN_PREFIX}_fpcheck.log" "${final_dir}/${RUN_PREFIX}_fpcheck.tandem.tsv"
  for i in "${!GENOMES[@]}"; do
    p="${OUT_PREFIXES[$i]}"
    rm -f "${final_dir}/${p}_fpcheck.log"
    # These sidecars describe an earlier run's elements and would not match the new
    # tables. This attempt's own, if it made any, are moved in afterwards.
    rm -f "${final_dir}/${p}_strand_recovery.tsv" "${final_dir}/${p}_reboundary.tsv"
    rm -rf "${final_dir}/${p}_pre_reboundary"
    if [[ "${FROZEN[$i]}" != true ]]; then
      "${RECORD[@]}" clear --indir "$final_dir" --prefix "$p" > /dev/null \
        || die "Could not clear the earlier outputs of ${p} in ${final_dir}"
    fi
  done
}

finish_run() {
  local i p
  # The steps that failed without stopping the run, noted by note_failed_step in the
  # staging dir, which goes next.
  local -a failed_steps=()
  [[ -s "$FAILED_STEPS" ]] && mapfile -t failed_steps < "$FAILED_STEPS" || true

  local elapsed=$((SECONDS - WRAPPER_START))
  printf 'FP-correction complete (%d attempt(s), total %d:%02d).\n' \
    "$attempt" $((elapsed / 60)) $((elapsed % 60))

  # Not plotted twice: after an interrupted clean-up the files plots read may be gone.
  local plots_failed=false
  if [[ "$RUN_PLOTS" == true && ! -e "${staging}/plotted" ]]; then
    echo ""
    echo "Post-completion plotting (disable with --no-plots)..."
    for i in "${!GENOMES[@]}"; do
      p="${OUT_PREFIXES[$i]}"
      if bash "${SELF_DIR}/plots.sh" \
           --prefix "$p" --genome "${abs_genomes[$i]}" \
           --indir "$final_dir"; then
        echo "Plots written to: ${final_dir}/${p}_plots"
      else
        echo "[WARN] plotting stage reported failures for ${p}; annotation outputs are unaffected." >&2
        # plots.sh reads the cluster table and the round-1 gene track, both working files
        failed_steps+=( "plotting (${p})" )
        plots_failed=true
      fi
    done
    [[ "$plots_failed" == true || "$results_incomplete" == true ]] || : > "${staging}/plotted"
  fi

  # Last, once every result is in place: a run that fails before here keeps all
  # it wrote. The module also says where the results are, so it runs with
  # --keep-intermediates too, removing nothing. Relative paths here are read from
  # this directory, the run folder, as the module runs from it.
  local -a cleanup_args=( --indir "$final_dir" --prefix "${OUT_PREFIXES[@]}"
                          --run-prefix "$RUN_PREFIX" --protect "${abs_genomes[@]}" )
  [[ -n "${abs_proteins:-}" ]] && cleanup_args+=( --protect "$abs_proteins" )
  # The default tools dir goes only when this run made it (and the module checks it
  # holds nothing but helpers); one the user named, or one already here, stays.
  if [[ "$USER_TOOLS_DIR" == true || "$TOOLS_DIR_PREEXISTED" == true ]]; then
    cleanup_args+=( --protect "$TOOLS_DIR" )
  else
    cleanup_args+=( --tools-dir "$TOOLS_DIR" )
  fi
  echo ""
  if [[ "$KEEP_INTERMEDIATES" == true ]]; then
    cleanup_args+=( --keep )
  elif (( ${#failed_steps[@]} > 0 )); then
    cleanup_args+=( --keep )
    local failed_list
    printf -v failed_list '%s, ' "${failed_steps[@]}"
    echo "Keeping the intermediate files so the failed steps can be redone: ${failed_list%, }"
  else
    echo "Removing intermediate files (keep them with --keep-intermediates)"
  fi
  "${CLEANUP[@]}" "${cleanup_args[@]}" \
    || echo "WARNING: the end-of-run clean-up failed (see above); the results in ${final_dir} are complete." >&2

  if [[ "$DEV_KEEP_FP_ROUNDS" == true ]]; then
    echo "[dev] --dev-keep-fp-rounds set: retaining staging dir ${staging}"
  elif [[ "$results_incomplete" == false && "$plots_failed" == false ]]; then
    rm -rf "$staging"
  fi

  echo ""
  if (( ${#failed_steps[@]} == 0 )); then
    echo "Done."
    return 0
  fi
  {
    echo "Finished, but INCOMPLETE (exit status ${EXIT_INCOMPLETE}). These steps failed:"
    printf '  - %s\n' "${failed_steps[@]}"
    echo "The results hold what was found without them. Run the same command again to repeat"
    echo "only the failed steps and what depends on them; what that needs is kept in"
    echo "${staging} (delete it if you will not)."
  } >&2
  exit "$EXIT_INCOMPLETE"
}

# ----------------------------
# Parse args
# ----------------------------
[[ $# -eq 0 ]] && { usage_short >&2; exit 1; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    --genome)
      # Variadic: consume every following token that is not a flag. RESETS the
      # list rather than appending, because run_fp_orchestrator replays the
      # original argv and then appends an overriding --genome; last must win.
      shift
      GENOMES=()
      while [[ $# -gt 0 && "$1" != --* ]]; do
        GENOMES+=( "$1" ); shift
      done
      (( ${#GENOMES[@]} > 0 )) || die "--genome requires at least one FASTA"
      ;;
    --proteins) PROTEINS="${2:-}"; shift 2;;
    --preset) PRESET="${2:-}"; shift 2;;
    --family-test) FAMILY_TEST="${2:-}"; shift 2;;
    --terminate_count) TERMINATE_COUNT="${2:-}"; shift 2;;
    --max-rounds) MAX_ROUNDS_OVERRIDE="${2:-}"; shift 2;;
    --threads) THREADS="${2:-}"; shift 2;;
    --out_prefix) OUT_PREFIX="${2:-}"; shift 2;;
    --run-trf) RUN_TRF=true; shift;;
    --no-trf) RUN_TRF=false; shift;;
    --fastltr) FASTLTR_MODE="${2:-}"; shift 2;;
    --no-fastltr) FASTLTR_MODE=off; shift;;
    --fastltr-args) FASTLTR_ARGS="${2:-}"; shift 2;;
    --run-sdust) RUN_SDUST=true; shift;;
    --no-sdust) RUN_SDUST=false; shift;;
    --ltr-timeout) LTR_TIMEOUT="${2:-}"; shift 2;;
    --sdust-args) SDUST_ARGS="${2:-}"; shift 2;;
    --max-dust-frac) MAX_DUST_FRAC="${2:-}"; shift 2;;
    --no-tandem-filter) RUN_TANDEM=false; shift;;
    --mutation-rate) MUTATION_RATE="${2:-}"; shift 2;;
    --keep-weak-hmm-pass2-matches) KEEP_WEAK_HMM_PASS2=true; shift;;
    --pass2-aligner) PASS2_ALIGNER="${2:-}"; shift 2;;
    --strand-recovery)
      STRAND_RECOVERY="${2:-}"
      # An empty value would fall through the -n guard below and silently turn
      # the stage off, which is the opposite of what typing the flag means.
      [[ -n "$STRAND_RECOVERY" ]] || die "--strand-recovery needs a value: conservative, balanced, sensitive or off"
      [[ "$STRAND_RECOVERY" == off ]] && STRAND_RECOVERY=""
      shift 2;;
    --strand-recovery-ppt) STRAND_RECOVERY_PPT=true; shift;;
    --no-strand-recovery-ppt) STRAND_RECOVERY_PPT=false; shift;;
    --reboundary) REBOUNDARY=true; shift;;
    --no-reboundary) REBOUNDARY=false; shift;;
    --fp-mask-threshold) FP_MASK_THRESHOLD="${2:-}"; shift 2;;
    --no-plots) RUN_PLOTS=false; shift;;
    --redetect) REDETECT=true; shift;;
    --keep-intermediates) KEEP_INTERMEDIATES=true; shift;;
    --tools-dir)
      TOOLS_DIR_ARG="${2:-}"
      [[ -n "$TOOLS_DIR_ARG" ]] || die "--tools-dir needs a directory"
      shift 2;;
    --dev-keep-fp-rounds) DEV_KEEP_FP_ROUNDS=true; shift;;      # hidden dev flag
    --dev-max-fp-rounds) MAX_FP_ROUNDS="${2:-}"; shift 2;;       # hidden dev flag
    --detect-args)
      parse_kv_string 1 "${2:-}"
      shift 2;;
    --detect-args-from-round)
      _from="${2:-}"
      _kv="${3:-}"
      [[ "$_from" =~ ^[1-9][0-9]*$ ]] || die "--detect-args-from-round requires a positive integer round number as the next argument"
      parse_kv_string "$_from" "$_kv"
      shift 3;;
    -h|--help) usage_short; exit 0;;
    --help-all) usage_all; exit 0;;
    *) die "Unknown argument: $1 (use --help)";;
  esac
done

(( ${#GENOMES[@]} > 0 )) || die "--genome is required"
for _g in "${GENOMES[@]}"; do
  [[ -f "$_g" ]] || die_missing_input "$_g" "Genome"
done
N_GENOMES=${#GENOMES[@]}
GENOME="${GENOMES[0]}"
if [[ -n "$PROTEINS" ]]; then
  [[ -f "$PROTEINS" ]] || die_missing_input "$PROTEINS" "Proteins"
fi

# A preset only fills in what the command line left open.
PRESET_OPTS=()             # for ltr_peel.detect
case "$PRESET" in
  default)
    : "${FASTLTR_MODE:=rescue}" "${FAMILY_TEST:=clades}";;
  animal)
    : "${FASTLTR_MODE:=all}" "${FAMILY_TEST:=support}"
    PRESET_OPTS=( --ltrharvest-partners 2 --pass2-targets ltr --weak-hits ltr )
    [[ "$RUN_TRF" == true ]] && PRESET_OPTS+=( --trf-long );;
  *) die "--preset must be default or animal (got '$PRESET')";;
esac
case "$FAMILY_TEST" in
  clades|support) ;;
  *) die "--family-test must be clades or support (got '$FAMILY_TEST')";;
esac

case "$FASTLTR_MODE" in
  rescue|all|off) ;;
  *) die "--fastltr must be all, rescue or off (got '$FASTLTR_MODE')";;
esac

# Validate FP-correction knobs.
[[ "$FP_MASK_THRESHOLD" =~ ^[0-9]*\.?[0-9]+$ ]] \
  || die "--fp-mask-threshold must be a number in [0,1] (got '$FP_MASK_THRESHOLD')"
awk -v x="$FP_MASK_THRESHOLD" 'BEGIN{exit !(x>=0 && x<=1)}' \
  || die "--fp-mask-threshold must be in [0,1] (got '$FP_MASK_THRESHOLD')"
[[ "$MAX_FP_ROUNDS" =~ ^[1-9][0-9]*$ ]] \
  || die "--dev-max-fp-rounds must be a positive integer (got '$MAX_FP_ROUNDS')"

# --ltr-timeout reaches detect as a number of seconds; reject junk before any work.
[[ "$LTR_TIMEOUT" =~ ^[0-9]+$ ]] \
  || die "--ltr-timeout must be a non-negative integer of seconds, 0 for no cap (got '$LTR_TIMEOUT')"

# Validate the sdust knobs. Checked even with --no-sdust so a typo never sits
# silently until someone turns the filter back on.
[[ "$MAX_DUST_FRAC" =~ ^[0-9]*\.?[0-9]+$ ]] \
  || die "--max-dust-frac must be a number in (0,1] (got '$MAX_DUST_FRAC')"
awk -v x="$MAX_DUST_FRAC" 'BEGIN{exit !(x>0 && x<=1)}' \
  || die "--max-dust-frac must be in (0,1] (got '$MAX_DUST_FRAC')"

# Validate the strand-recovery knobs here, before any detection starts. The
# stage itself runs last, after every expensive one, so a missing aligner or a
# typo'd preset has to fail in the first second rather than the last.
if [[ -n "$STRAND_RECOVERY" ]]; then
  case "$STRAND_RECOVERY" in
    conservative|balanced|sensitive) ;;
    *) die "--strand-recovery must be conservative, balanced, sensitive or off (got '$STRAND_RECOVERY')";;
  esac
fi

# Re-boundarying (templates found with BLAST; on by default) and strand recovery (every
# preset uses dc-megablast; off by default) both need BLAST+.
if [[ -n "$STRAND_RECOVERY" || "$REBOUNDARY" == true ]]; then
  { command -v blastn && command -v makeblastdb; } >/dev/null 2>&1 \
    || die "re-boundarying (on by default) and strand recovery need blastn and makeblastdb on PATH: install BLAST+ (it is in environment.yml), or turn them off with --no-reboundary --strand-recovery off"
fi

if [[ -n "$STRAND_RECOVERY" && "$STRAND_RECOVERY" != conservative ]]; then
  command -v minimap2 >/dev/null 2>&1 \
    || die "--strand-recovery ${STRAND_RECOVERY} needs minimap2 on PATH for two of its four views; it is in environment.yml, or use --strand-recovery conservative, or turn it off with --strand-recovery off"
fi

# --tools-dir is settled once, by the orchestrator, and reaches the workers as
# LTR_PEEL_TOOLS_DIR. A worker replays this argv from inside a staging
# directory, where a relative path names a different directory, so it ignores
# the flag's value and keeps the absolute path it inherits.
if [[ -n "$TOOLS_DIR_ARG" && -z "${_LTR_PEEL_WORKER:-}" ]]; then
  mkdir -p -- "$TOOLS_DIR_ARG" || die "Cannot create --tools-dir ${TOOLS_DIR_ARG}"
  LTR_PEEL_TOOLS_DIR="$(abspath "$TOOLS_DIR_ARG")"
  export LTR_PEEL_TOOLS_DIR
  USER_TOOLS_DIR=true
elif [[ -n "${LTR_PEEL_TOOLS_DIR:-}" && -z "${_LTR_PEEL_WORKER:-}" ]]; then
  # The same for one set in the environment: workers run in round<N>/ and the
  # merged stage in its own folder, where a relative path would fetch into (and
  # promote_fp_outputs could then remove) a folder of that name there.
  case "$LTR_PEEL_TOOLS_DIR" in
    /*) ;;
    *) LTR_PEEL_TOOLS_DIR="${PWD}/${LTR_PEEL_TOOLS_DIR#./}";;
  esac
  export LTR_PEEL_TOOLS_DIR
fi

# ----------------------------
# Derived names
# ----------------------------
declare -a GENOME_PREFIXES=() OUT_PREFIXES=()
for _g in "${GENOMES[@]}"; do
  GENOME_PREFIXES+=( "$(genome_prefix_of "$_g")" )
done
genome_prefix="${GENOME_PREFIXES[0]}"

if (( N_GENOMES == 1 )); then
  # Single genome: --out_prefix names this genome's outputs AND the family
  # namespace, exactly as before. tools_base keeps the historic rule so a run
  # without --out_prefix still gets ./<genome_prefix>_tools.
  if [[ -n "$OUT_PREFIX" ]]; then
    tools_base="$OUT_PREFIX"
  else
    tools_base="$genome_prefix"
    OUT_PREFIX="${genome_prefix}_LTRs"
  fi
  OUT_PREFIXES=( "$OUT_PREFIX" )
  RUN_PREFIX="$OUT_PREFIX"
  TOOLS_DIR="${LTR_PEEL_TOOLS_DIR:-./${tools_base}_tools}"
else
  # Multi genome: every genome keeps its own auto-derived prefix; --out_prefix
  # names only the shared pool (families, merged cluster tables, staging).
  RUN_PREFIX="${OUT_PREFIX:-merged}"
  for _p in "${GENOME_PREFIXES[@]}"; do
    OUT_PREFIXES+=( "${_p}_LTRs" )
  done
  OUT_PREFIX="${OUT_PREFIXES[0]}"
  TOOLS_DIR="${LTR_PEEL_TOOLS_DIR:-./${RUN_PREFIX}_tools}"
fi

# Noted before anything can make it (the Kmer2LTR check below may clone into it): a
# default tools dir already here was left by an earlier run, filled by hand for
# offline use, or is a folder of the user's that shares the name. Never this run's
# to remove.
TOOLS_DIR_PREEXISTED=false
[[ -e "$TOOLS_DIR" || -L "$TOOLS_DIR" ]] && TOOLS_DIR_PREEXISTED=true

if (( N_GENOMES > 1 )); then
  echo "Genomes:         ${N_GENOMES}"
  for _i in "${!GENOMES[@]}"; do
    echo "  [$((_i+1))] ${GENOMES[$_i]}  ->  ${OUT_PREFIXES[$_i]}"
  done
  echo "Run prefix:      ${RUN_PREFIX}"
else
  echo "Output prefix:   ${OUT_PREFIX}"
fi
echo "Tools directory: ${TOOLS_DIR}"

# Preflight guards. Multi-genome only, so the single-genome path is untouched
# and pays no extra genome read. The worker always receives exactly one genome,
# so these only ever fire in the orchestrator.
if (( N_GENOMES > 1 )); then
  check_unique_basenames
  check_unique_seqids
fi

# Every Python step is a module of the installed package rather than a file
# sitting next to this script, so the driver behaves identically whether it was
# installed with `pip install .`, run from a source checkout with PYTHONPATH=src,
# or run inside the container. The `ltr_peel` console script exports
# LTR_PEEL_PYTHON to pin the interpreter that owns the package; invoking this
# file directly as `bash ltr_peel.sh` falls back to python3 on PATH.
PY="${LTR_PEEL_PYTHON:-python3}"
"$PY" -c 'import ltr_peel' 2>/dev/null || die \
  "the ltr_peel package is not importable by '$PY'.
  Install it (pip install ltr_peel) or point LTR_PEEL_PYTHON at an interpreter that has it."

DETECT=(    "$PY" -m ltr_peel.detect    )
MASK=(      "$PY" -m ltr_peel.mask      )
RECONCILE=( "$PY" -m ltr_peel.reconcile )
ANNOTATE=(  "$PY" -m ltr_peel.annotate  )
GFF3=(      "$PY" -m ltr_peel.gff3      )
FLAG_FP=(   "$PY" -m ltr_peel.flag_fp   )
RECOVER=(   "$PY" -m ltr_peel.recover_strand )
RECORD=(    "$PY" -m ltr_peel.record    )
REBOUND=(   "$PY" -m ltr_peel.reboundary )
CLEANUP=(   "$PY" -m ltr_peel.cleanup   )

# --reboundary hands Kmer2LTR the pair each element was called with and credits the
# templates' ends; a Kmer2LTR without that support would inflate every re-bounded
# K2P. Checked now (cloning it if it must), not hours later in the annotation stage.
if [[ "$REBOUNDARY" == true ]]; then
  rb_rc=0
  "$PY" -c 'import sys
from ltr_peel import kmer2ltr
try:
    kmer2ltr.api(sys.argv[1])
except kmer2ltr.IncompatibleKmer2LTR as exc:
    print(f"ERROR: re-boundarying (on by default) needs a newer Kmer2LTR: {exc}",
          file=sys.stderr)
    sys.exit(3)
except RuntimeError:
    pass                                    # not there yet: the rounds clone it' "$TOOLS_DIR" \
    || rb_rc=$?
  if (( rb_rc == 3 )); then
    echo "  Update Kmer2LTR, or run with --no-reboundary." >&2
    exit 3
  fi
fi

# ----------------------------
# Config: IUPAC codes to use for successive rounds (exclude V)
# ----------------------------
# Resolved before the orchestrator branches off: the round cap is one of the
# settings a genome's detection record holds.
IUPAC_SEQ=(N R D Y S W K M B H)   # 10 codes => up to 10 rounds
IUPAC_MAX="${#IUPAC_SEQ[@]}"       # 10

if [[ -n "$MAX_ROUNDS_OVERRIDE" ]]; then
  [[ "$MAX_ROUNDS_OVERRIDE" =~ ^[1-9][0-9]*$ ]] || die "--max-rounds must be a positive integer"
  if [[ "$MAX_ROUNDS_OVERRIDE" -gt "$IUPAC_MAX" ]]; then
    echo "WARNING: --max-rounds ${MAX_ROUNDS_OVERRIDE} exceeds IUPAC code limit (${IUPAC_MAX}); capping at ${IUPAC_MAX}." >&2
    MAX_ROUNDS="$IUPAC_MAX"
  else
    MAX_ROUNDS="$MAX_ROUNDS_OVERRIDE"
  fi
else
  MAX_ROUNDS="$IUPAC_MAX"
fi

# ----------------------------
# Orchestrator vs. worker
# ----------------------------
# The top-level invocation orchestrates the (possibly iterated) FP-masking
# re-runs, each isolated in its own staging dir. Every attempt re-execs this
# script with _LTR_PEEL_WORKER=1 set, which skips orchestration and
# runs exactly one detection pipeline in the current (isolated) directory.
if [[ -z "${_LTR_PEEL_WORKER:-}" ]]; then
  run_fp_orchestrator
  exit $?
fi

echo "Max rounds set to: ${MAX_ROUNDS}"

# ----------------------------
# Static args
# ----------------------------
SCN_MIN_LTR_LEN=10
SCN_MIN_RET_LEN=80
SCN_MIN_INT_LEN=0
LTR_MAXLENLTR=7000
LTR_MINDISTLTR=100
LTR_MINLENLTR=100
LTR_VIC=60
LTR_SIMILAR=70
LTR_SEED=15
LTR_XDROP=10
LTR_MINTSD=0
LTR_MAXTSD=0

LTRF_W=2
LTRF_C="-C"
LTRF_p=20
LTRF_M="0.00"
LTRF_S="0.0"
LTRF_d=100
LTRF_l=100
LTRF_L=7000

if [[ "$RUN_TRF" == true ]]; then
  TRF_OPTS=(--trf --trf-args "-a 5 -b 30 -g 30 -G 1 -s 150 -p 10" --trf-min-copy 40)
else
  TRF_OPTS=(--no-trf)
fi

FASTLTR_OPTS=(--fastltr "$FASTLTR_MODE")
[[ -n "$FASTLTR_ARGS" ]] && FASTLTR_OPTS+=(--fastltr-args "$FASTLTR_ARGS")

SDUST_OPTS=()
if [[ "$RUN_SDUST" == true ]]; then
  SDUST_OPTS=(--sdust --sdust-args "$SDUST_ARGS" --max-dust-frac "$MAX_DUST_FRAC")
fi

WEAK_HMM_OPTS=()
if [[ "$KEEP_WEAK_HMM_PASS2" == true ]]; then
  WEAK_HMM_OPTS=(--keep-weak-hmm-pass2-matches)
fi
PASS2_ALIGNER_OPTS=(--pass2-aligner "$PASS2_ALIGNER")

SIZE=500000
TESORTER_RULE="70-75-80"
TSD_PASS2="--tsd-pass2"
NESTED_FLANK_MIN=10
NESTED_BASE_MIN=800
FAR_CHARACTER="V"
MASK_DISTANCE=15000

base_scn_max_ret=150000
base_scn_max_int=140000
base_maxdistltr=15000
base_LTRF_D=15000

overlap_for_round() {
  local r="$1"
  echo $((25000 + (r-1)*15000))
}

orig_genome="$GENOME"
# Namespaced by prefix: several genomes share one staging directory, and a
# fixed name would let genome 2 clobber genome 1's pass-2 library.
temp_lib="temp_ltr_2pass_lib_${OUT_PREFIX}.fa"

# ----------------------------
# Main loop
# ----------------------------
libs=()
# Tracks every round that produced a non-empty lib (used for the reconciler at the end)
completed_round_prefixes=()
incomplete=false             # a round crashed, or some of a genome's chunks did

for (( round=1; round<=MAX_ROUNDS; round++ )); do
  round_tag="r${round}"
  out_prefix_round="${OUT_PREFIX}_${round_tag}"

  if [[ "$round" -eq 1 ]]; then
    genome_in="$orig_genome"
  else
    genome_in="${orig_genome}_r$((round-1)).fa"
    [[ -f "$genome_in" ]] || is_done "${OUT_PREFIX}.${round_tag}" \
      || die "Expected masked genome not found for round ${round}: $genome_in"
  fi

  scn_max_ret=$((base_scn_max_ret + (round-1)*15000))
  maxdistltr=$((base_maxdistltr + (round-1)*15000))
  ltrf_D=$((base_LTRF_D + (round-1)*15000))
  scn_max_int=$((base_scn_max_int * round))
  overlap="$(overlap_for_round "$round")"

  # Same-round nested inners get rewritten with this round's own IUPAC char so
  # the per-round _ltr.fa stays consistent with cross-round nesting (where the
  # inner is already IUPAC-masked via the masked input genome). Without this,
  # same-round outers feed chimeric references (inner seq embedded) into the
  # next round's temp_lib -> TEsorter pass-2.
  this_round_char="${IUPAC_SEQ[$((round-1))]}"

  ltrharvest_args="-mindistltr ${LTR_MINDISTLTR} -minlenltr ${LTR_MINLENLTR} -maxlenltr ${LTR_MAXLENLTR} -mintsd ${LTR_MINTSD} -maxtsd ${LTR_MAXTSD} -similar ${LTR_SIMILAR} -vic ${LTR_VIC} -seed ${LTR_SEED} -seqids yes -xdrop ${LTR_XDROP} -maxdistltr ${maxdistltr}"
  ltrfinder_args="-w ${LTRF_W} ${LTRF_C} -D ${ltrf_D} -d ${LTRF_d} -L ${LTRF_L} -l ${LTRF_l} -p ${LTRF_p} -M ${LTRF_M} -S ${LTRF_S}"

  pass2_opts=()
  if [[ "$round" -ge 2 ]]; then
    req=""
    for ((i=0; i<=round-2; i++)); do
      req+="${IUPAC_SEQ[$i]},"
    done
    req="${req%,}"
    pass2_opts+=(
      --pass2-classified-fasta "$temp_lib"
      --require-run-chars "$req"
      --exclude-run-char "$FAR_CHARACTER"   # rounds 2+ always exclude V
    )
  fi

  protein_opts=()
  if [[ -n "$PROTEINS" ]]; then
    protein_opts+=( --proteins "$PROTEINS" )
  fi

  declare -a extra_round_args=()
  build_extra_args_for_round "$round" extra_round_args

  echo "============================================================"
  echo "Round ${round} / ${MAX_ROUNDS} (${round_tag})"
  echo "  genome_in:          $genome_in"
  echo "  out_prefix:         $out_prefix_round"
  echo "  scn-max-ret-len:    $scn_max_ret"
  echo "  scn-max-int-len:    $scn_max_int"
  echo "  -maxdistltr:        $maxdistltr"
  echo "  ltrfinder -D:       $ltrf_D"
  echo "  overlap:            $overlap"
  if [[ "$round" -ge 2 ]]; then
    echo "  pass2 lib:          $temp_lib"
    echo "  require-run-chars:  $req"
    echo "  exclude-run-char:   $FAR_CHARACTER"
  fi
  if [[ "$RUN_SDUST" == true ]]; then
    echo "  sdust filter:       ${SDUST_ARGS} (max-dust-frac ${MAX_DUST_FRAC})"
  fi
  if [[ "${#extra_round_args[@]}" -gt 0 ]]; then
    echo "  extra detect args:  ${extra_round_args[*]}"
  fi

  lib="${out_prefix_round}_ltr.fa"
  detect_exit=0
  if is_done "${OUT_PREFIX}.${round_tag}"; then
    echo "Round ${round} was finished by the interrupted run; reusing it."
  else
    # Whatever a stopped run left of deeper rounds was built on this one.
    for ((i=round+1; i<=IUPAC_MAX; i++)); do
      rm -rf "${OUT_PREFIX}_r${i}"_ltr.* "${OUT_PREFIX}_r${i}.work" "${orig_genome}_r$((i-1)).fa"* \
             ".progress/${OUT_PREFIX}.r${i}"
    done
    mkdir -p .progress
    round_failures=".progress/${OUT_PREFIX}.${round_tag}.failed"
    rm -f "$round_failures"
    set -x
    "${DETECT[@]}" \
      --genome "$genome_in" \
      "${protein_opts[@]}" \
      --threads "$THREADS" \
      --out-prefix "$out_prefix_round" \
      --tools-dir "$TOOLS_DIR" \
      --scn-min-ltr-len "$SCN_MIN_LTR_LEN" \
      --scn-min-ret-len "$SCN_MIN_RET_LEN" \
      --scn-max-ret-len "$scn_max_ret" \
      --scn-min-int-len "$SCN_MIN_INT_LEN" \
      --scn-max-int-len "$scn_max_int" \
      --ltrharvest-args "$ltrharvest_args" \
      --ltrfinder-args "$ltrfinder_args" \
      "${TRF_OPTS[@]}" \
      "${FASTLTR_OPTS[@]}" \
      "${PRESET_OPTS[@]}" \
      "${SDUST_OPTS[@]}" \
      --size "$SIZE" \
      --overlap "$overlap" \
      --tesorter-rule "$TESORTER_RULE" \
      $TSD_PASS2 \
      --nested-flank-min "$NESTED_FLANK_MIN" \
      --nested-base-min "$NESTED_BASE_MIN" \
      --same-round-inner-char "$this_round_char" \
      --mutation-rate "$MUTATION_RATE" \
      "${pass2_opts[@]}" \
      "${WEAK_HMM_OPTS[@]}" \
      "${PASS2_ALIGNER_OPTS[@]}" \
      --ltr-timeout "$LTR_TIMEOUT" \
      --resume \
      --failed-steps-file "$round_failures" \
      "${extra_round_args[@]}" \
      || detect_exit=$?
    set +x
  fi

  if (( detect_exit != 0 && detect_exit != EXIT_NOTHING_FOUND )); then
    echo "" >&2
    echo "============================================================" >&2
    echo "ERROR: detection failed in round ${round} (exit ${detect_exit}; the reason is above)." >&2
    (( detect_exit > 128 )) && echo "The process was killed, most often for running out of memory." >&2
    echo "============================================================" >&2
    if (( ${#completed_round_prefixes[@]} == 0 )); then
      exit 1
    fi
    echo "Going on with the ${#completed_round_prefixes[@]} finished round(s); deeper nested elements are missing." >&2
    note_failed_step "detection round ${round} of ${OUT_PREFIX}"
    incomplete=true
    break
  fi
  if [[ -s "${round_failures:-}" ]] && ! is_done "${OUT_PREFIX}.${round_tag}"; then
    while IFS= read -r _f; do note_failed_step "$_f"; done < "$round_failures"
    incomplete=true
  elif [[ "$incomplete" == false ]]; then
    mark_done "${OUT_PREFIX}.${round_tag}"
  fi
  # The masked copy of the genome this round searched has no further use.
  (( round > 1 )) && rm -f "${genome_in}" "${genome_in}".*

  if [[ ! -s "$lib" ]]; then
    echo "Round ${round} found no elements. No further rounds will be run."
    break
  fi

  n_hits="$(count_fasta_headers "$lib")"
  echo "Round ${round}: detected ${n_hits} LTR-RTs in ${lib}"

  # Record this successful round for the post-loop reconciler
  completed_round_prefixes+=( "$out_prefix_round" )

  if [[ "$n_hits" -lt "$TERMINATE_COUNT" ]]; then
    echo "Terminate: ${n_hits} < ${TERMINATE_COUNT}. No further rounds will be run."
    break
  fi

  if [[ "$round" -eq "$MAX_ROUNDS" ]]; then
    echo "Reached MAX_ROUNDS=${MAX_ROUNDS}. Stopping."
    break
  fi

  # Prepare for next round: mask original genome
  next_feature_char="${IUPAC_SEQ[$((round-1))]}"
  masked_out="${orig_genome}_r${round}.fa"

  extra_mask_opts=()
  extra_features_tmp=""

  if [[ -s "$masked_out" ]] || is_done "${OUT_PREFIX}.r$((round+1))"; then
    echo "The genome masked after round ${round} is already there or no longer needed."
  else
    if (( ${#libs[@]} > 0 )); then
      extra_features_tmp="./${OUT_PREFIX}.extra_features.fa"   # one name, so a rerun replaces it
      cat "${libs[@]}" > "$extra_features_tmp"
      extra_mask_opts+=( --extra-features-fasta "$extra_features_tmp" )
    fi

    echo "Masking original genome for next round: feature-character=${next_feature_char} -> ${masked_out}"
    if (( ${#libs[@]} > 0 )); then
      echo "  extra-features-fasta: r1..r$((round-1)) (${#libs[@]} libs) => $extra_features_tmp"
    else
      echo "  extra-features-fasta: (none; round 1 special-case)"
    fi

    set -x
    "${MASK[@]}" \
      --features-fasta "$lib" \
      --genome "$orig_genome" \
      --feature-character "$next_feature_char" \
      --far-character "$FAR_CHARACTER" \
      --distance "$MASK_DISTANCE" \
      "${extra_mask_opts[@]}" > "${masked_out}.part"
    set +x

    rm -f "$extra_features_tmp" 2>/dev/null || true

    [[ -s "${masked_out}.part" ]] || die "Masked genome output is empty: $masked_out"
    mv "${masked_out}.part" "$masked_out"
  fi

  libs+=( "$lib" )
  echo "Rebuilding ${temp_lib} from ${#libs[@]} libraries..."
  clean_and_concat_libs "$temp_lib" "${libs[@]}"
done

# Rounds that crash exit above, so none completed means none found anything.
if (( ${#completed_round_prefixes[@]} == 0 )); then
  [[ "$incomplete" == true ]] && die "Nothing was found, but part of the genome could not be searched (see above)."
  echo "No LTR-RT was found in ${GENOME}."
  exit "$EXIT_NOTHING_FOUND"
fi

# ----------------------------
# Reconcile nested-status across rounds into depth-bucketed outputs.
# Each element's inward-chain depth (how many LTR-RT layers are nested inside
# it) determines which {OUT_PREFIX}_depth{N}_ltr.{tsv,fa} file it lands in.
# The raw per-round {OUT_PREFIX}_r{N}_ltr.* files are left untouched.
# ----------------------------
if (( ${#completed_round_prefixes[@]} > 0 )); then
  recon_tsv_args=()
  recon_fa_args=()
  for prefix in "${completed_round_prefixes[@]}"; do
    recon_tsv_args+=( "${prefix}_ltr.tsv" )
    recon_fa_args+=(  "${prefix}_ltr.fa"  )
  done

  echo ""
  echo "============================================================"
  echo "Reconciling ${#completed_round_prefixes[@]} round(s) into depth-bucketed outputs..."
  rm -f "${OUT_PREFIX}"_depth*_ltr.*
  set -x
  "${RECONCILE[@]}" \
    --out-prefix "$OUT_PREFIX" \
    --tsv "${recon_tsv_args[@]}" \
    --fa  "${recon_fa_args[@]}" \
    --genome "$orig_genome" \
    --tools-dir "$TOOLS_DIR"
  set +x
fi

# Cleanup. TOOLS_DIR is deliberately left in place: the merged stage runs in the
# orchestrator and needs the Kmer2LTR clone that lives inside it. The
# orchestrator removes every tools dir once the merged stage is done. The
# pass-2 library goes with the index TEsorter2 builds beside it (pyfastx's .fxi),
# which would otherwise be promoted into the results.
rm -f "$temp_lib" "$temp_lib".* 2>/dev/null || true

WRAPPER_ELAPSED=$((SECONDS - WRAPPER_START))
WRAPPER_H=$((WRAPPER_ELAPSED / 3600))
WRAPPER_M=$(( (WRAPPER_ELAPSED % 3600) / 60 ))
WRAPPER_S=$((WRAPPER_ELAPSED % 60))
if [[ "$WRAPPER_H" -gt 0 ]]; then
  WRAPPER_TIME="${WRAPPER_H}:$(printf '%02d' $WRAPPER_M):$(printf '%02d' $WRAPPER_S)"
else
  WRAPPER_TIME="${WRAPPER_M}:$(printf '%02d' $WRAPPER_S)"
fi
echo ""
echo "Detection complete for ${OUT_PREFIX} (${WRAPPER_TIME})."
[[ "$incomplete" == false ]] || exit "$EXIT_INCOMPLETE"
mark_done "${OUT_PREFIX}.detected"
