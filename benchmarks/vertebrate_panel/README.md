# LTR_peel on vertebrate genomes, its weaknesses and tested changes that fix most of them

LTR_peel was developed on simulated genomes and plants. This page records what happened when it was run on 242
animal genomes of the Vertebrate Genomes Project (VGP), which weaknesses that exposed, and how a series of candidate
changes performed on a small panel of genomes with reference annotations. Most of the changes are now in LTR_peel as
`--preset animal`, whose results are in the [next section](#results-of---preset-animal). The rest of the page describes
the prototypes, which exist as patches in this folder.

The prototypes were run on 2026-12-03 with LTR_peel 1.0.1 (commit fa36482) and TEsorter2 commit cc9b195.

The short version.

- With its default settings LTR_peel throws away most real elements in many vertebrate genomes. The step that
  hard-masks the genome and reruns detection when more than 10% of elements sit in "false" families fired in 144 of 244
  genomes. Switching it off (`--fp-mask-threshold 1`, an existing flag) raised the recall of EDTA intact elements from
  65% to 97% in a tunicate, from 20% to 81% in kakapo and from 6% to 85% in the Dalmatian pelican.
- Five further changes, tested together as variant "v4", raised the share of reference elements found in every panel
  genome and cut run time on satellite-rich assemblies. They are a mask for long-unit tandem repeats, FastLTR on
  every chunk, a stricter rule for weak protein hits, a fix for how LTRharvest resolves overlapping pairs, and
  similarity targets limited to LTR-classified elements. One more change adds retroviral genus labels from GyDB.

| Genome | Reference elements | Found by current code (%) | Found by v4 (%) | Run time, current | Run time, v4 |
|---|---|---|---|---|---|
| Human, CHM13 chr17 to 22, X, Y | 4,706 | 20.8 | 38.5 | 2 h 42 min | 1 h 10 min |
| Egyptian rousette bat | 1,518 | 53.6 | 58.9 | 14 min | 22 min |
| Chicken | 555 | 41.6 | 50.8 | 1 h 26 min | 47 min |
| Zebra finch | 2,015 | 61.1 | 66.5 | 2 h 16 min | 1 h 34 min |
| Three-spined stickleback | 1,167 | 87.7 | 88.3 | 1 h 56 min | 56 min |
| Torafugu | 291 | 77.0 | 79.4 (variant v3) | 1 h 37 min | 1 h 06 min |

- Both columns already have mask-and-rerun switched off, so the table shows only what the five further changes add.
- The main loss that remains is old elements without protein domains, above all in mammals. In an analysis on an
  intermediate variant, admitting candidates that have relatives recovered a further 15 points of human recall
  (29.2% to about 44.6%), but the rule lets L1 in and is not ready. It was not tried on v4.
- The gain in recall comes with more calls. Calls with an LTR that RepeatMasker labels LINE fall from current code to
  v4 in the bat (848 to 820) and chicken (718 to 585), and rise in human (167 to 294), zebra finch (244 to 543) and
  stickleback (372 to 469). One admission route grows most, similarity to an element that has only a target-site
  duplication and no TG..CA ends. In the bat it went from 7 to 492 LINE-labelled calls, and it holds most of the
  increase in human and zebra finch. The page gives the numbers needed to decide between filtering that route and
  marking it as low confidence.

## Results of `--preset animal`

Run on 2026-12-17 with the released TEsorter2 2.0.0 (commit 58f8d8a). "Before" is variant `base`, the old code with
mask-and-rerun switched off, and so is "preset" here. Found is the share of reference elements called with 80%
reciprocal overlap. The last columns are the share of calls whose two LTRs RepeatMasker both labels as LTR elements.

| Genome | Found, before (%) | Found, preset (%) | Calls, before | Calls, preset | Both LTRs labelled LTR, before (%) | Preset (%) |
|---|---|---|---|---|---|---|
| Human, CHM13 chr17 to 22, X, Y | 20.8 | 39.0 | 1,603 | 3,712 | 64.8 | 51.7 |
| Egyptian rousette bat | 53.6 | 59.4 | 2,305 | 1,658 | 45 | 69.2 |
| Chicken | 41.6 | 50.8 | 2,035 | 2,108 | 9.1 | 14.0 |
| Zebra finch | 61.1 | 67.3 | 5,331 | 5,614 | 49.4 | 52.8 |
| Three-spined stickleback | 87.7 | 89.0 | 3,436 | 3,676 | 16.2 | 15.8 |
| Torafugu | 77.0 | 81.4 | 1,791 | 1,842 | 11.0 | 11.7 |

Against EDTA intact elements, same start and end (section 1 uses 80% reciprocal overlap):

| Genome | Before, mask-and-rerun on (production) (%) | Before, off (%) | Preset, off (%) | Preset, on (%) |
|---|---|---|---|---|
| Kakapo | 19.6 | 81.0 | 93.3 | 93.3, not triggered |
| Pelican | 5.7 | 84.9 | 89.5 | 89.5, not triggered |
| Tunicate | 63.9 | 96.2 | 98.0 (8,320 calls) | 97.8 (7,907 calls) |

- Two things differ from `v4`. An element known by its TSD alone needs an exact TSD, and TG..CA ends before others can
  inherit from it (section 7). Families are also kept on exact TSDs or protein domains (section 1).
- Those rules were chosen on human, bat and stickleback candidates. The other genomes played no part in the choice.
- Mask-and-rerun stays on in the preset, because the new family test no longer calls real families false. It did not
  trigger in human either. In dog (8 chromosomes, 1,202 reference elements) it did. 83% of calls were in false
  families there, nearly all of them SINEs, and only one of those calls was a reference element. Dog found 5.2% with it on or
  off, with 392 against 524 calls.
- Few dog elements are found because 950 of the 1,202 have LTRs more than 20% diverged. Of the 37 below 10%, 28 are.

## Contents

1. [How LTR_peel decides what to keep](#how-ltr_peel-decides-what-to-keep)
2. [What the production runs showed](#what-the-production-runs-showed)
3. [The test panel and how runs were scored](#the-test-panel-and-how-runs-were-scored)
4. [Variants](#variants)
5. [Results, one change at a time](#results-one-change-at-a-time)
6. [What to implement, in order](#what-to-implement-in-order)
7. [What is not solved](#what-is-not-solved)
8. [Limits of this benchmark](#limits-of-this-benchmark)
9. [Files in this folder and how to rerun](#files-in-this-folder-and-how-to-rerun)

## How LTR_peel decides what to keep

The steps that matter for this page, in the order they run.

1. The genome is cut into 500 kb chunks. Genes are masked with miniprot, and tandem repeats with units of at most
   10 bp and at least 40 copies are masked with TRF-mod (`-a 5 -b 30 -g 30 -G 1 -s 150 -p 10`, `--trf-min-copy 40`).
2. LTRharvest (`-similar 70 -seed 15 -xdrop 10 -maxdistltr 15000`, growing by 15 kb per round) and LTR_FINDER
   (`-p 20`) propose pairs of long terminal repeats in every chunk. Each caller is stopped after 300 s per chunk
   (`--ltr-timeout`). A third caller, FastLTR, runs only on chunks where that cap cut the others short
   (`--fastltr rescue`, the default).
3. Candidates pass a length filter and a low-complexity filter (sdust), and Kmer2LTR sets their boundaries.
4. TEsorter2 classifies the bounded candidates against REXdb protein models (pass 1). Candidates without a
   classification are then aligned to classified ones with minimap2 and inherit a class when identity is at least 70%
   and both sequences are at least 75% covered (pass 2, rule `70-75-80`). Candidates with an exact target-site
   duplication (TSD) are added to the pass-2 targets as `LTR/unknown/unknown`.
5. A candidate is kept only if it has a protein hit, a TSD, or a pass-2 match. A candidate with any protein hit below
   the classification threshold also gets an `LTR/unknown/unknown` row ("weak hit" in this page).
6. Overlapping candidates are resolved, kept elements are masked, and the round repeats (up to 10 rounds) to find
   elements that were hidden inside others.
7. After the last round `flag_fp` clusters all elements into families. A family of at least 10 members is "safe" if at
   least 51% of its members share one named clade, "recovered" if more than 51% of its members share internal
   sequence with another member, and a false positive otherwise. If more than 10% of all elements are in false
   families (`--fp-mask-threshold 0.10`), the false families are hard-masked in the genome and the whole detection is
   run again on the masked genome.

## What the production runs showed

The scan covered the 242 genomes whose production runs had finished on 2026-12-03 (118 birds, 93 ray-finned fishes,
15 squamates, 8 tunicates, 3 lancelets, 1 mammal, 1 cartilaginous fish, 1 amphibian, 1 hemichordate and 1 starfish).
All used `--proteins`, `--strand-recovery sensitive`, `--mutation-rate 2.2e-9` and default settings otherwise. Some
tables include two genomes that finished during the scan (244). Recall against EDTA uses the 239 genomes that had an
EDTA intact-element annotation. The scan tables are not kept in this repository, so the numbers are given in full.

**Mask-and-rerun removes real families.**
- It fired in 144 of 244 genomes. The mask covered 3.3% of the genome at the median and up to 14.3% (151 Mb in a
  catfish). Twelve genomes lost more than 10% of their sequence to it.
- EDTA intact LTR elements covered at least 50% by one LTR_peel call, pooled over genomes, were 96.2% (76,148 of
  79,131) in the 98 genomes where the mask did not run and 85.9% (136,341 of 158,722) in the 141 where it did. Birds
  are hit hardest, 73.0% in 53 masked birds against 96.3% in 64 unmasked ones. Fishes are 93.1% against 96.2%. All 15
  squamates were masked (87.4%).
- 46.4% of all missed EDTA elements (11,777 of 25,364) belong to families with at least 5 intact copies of which
  fewer than half were found. Only 60 of those 269 families lost every copy, so the loss is partial within families.
- The cause is in step 7 above. A member counts toward a named clade only if neither its superfamily nor its clade is
  `unknown` or `mixture` (`is_real_clade` in `flag_fp.py`). REXdb gives retroviruses no clade. All 191,814 calls
  classified `Retrovirus` in the 242 genomes have clade `unknown`, so endogenous retrovirus families can never pass
  the first test.
- Re-detection on the masked genome took 26.5% of all core-hours (3,628 of 13,689, tool wall time times threads) and
  the family check before it another 10.8%. Of 38 failed jobs, 33 ran out of memory, and a failing blastn inside the
  family check was flagged in 31.

**Old elements are lost at the evidence gate.**
- In the bat, 98.0% of reference elements whose LTRs are 0 to 5% diverged from their family consensus were found,
  then 82.5%, 62.5% and 39.9% in the next three 5-point bins, and 12.8% above 20%. Overall 53.6% of 1,518 (reference
  rebuilt from the RepeatMasker track made with the assembly's RepeatModeler library).
- Against the curated-library track of the same bat, 19 of 4,225 reference elements were found (0.4%) and none of
  2,681 ERVL-MaLR. 94% of those reference elements are more than 20% diverged.
- Across the 242 genomes the evidence gate discards 68% of bounded candidates (10.3 of 15.1 million).

**The classification is built for plants.**
- 61.0% of 1,059,602 calls have superfamily `unknown` (birds 55%, fishes 71%, squamates 36%) and 92.1% have clade
  `unknown`. No retroviral genus is assigned.
- No call carries a DIRS, Ngaro or Penelope label, although 355 calls contain a DIRS domain and 341 a Penelope
  domain. RepeatModeler2 libraries hold at least three DIRS families in 65 of 92 fishes and Ngaro in 72 of 92.

**Only intact elements are reported.** Every call has two LTRs. Calls cover 6.8% (bat), 27.5% (chicken), 30.8% (zebra
finch), 36.1% (torafugu) and 42.6% (stickleback) of the base pairs that RepeatMasker labels LTR. There are no solo
LTRs, no fragments and no family library.

**Many calls without a protein domain are not LTR retrotransposons.** This is measured in
[../false_calls/](../false_calls/README.md). Two figures from the scan belong here. 9.05% of all calls have fewer than
50 bp between their two LTRs (fishes 11.0%, birds 8.6%, squamates 3.0%), and the tandem pre-mask covers only
microsatellites (step 1 above).

**Cost and robustness.**
- Only 0.67% of caller runs on a chunk hit the 300 s cap, but 240 of 242 genomes have some, and at 300 s each they
  add up to an estimated 24.4% of core-hours.
- Rounds after the first yield 8.4% of kept calls for 25.1% of core-hours.
- Four runs that finished with exit code 0 had lost one round to a crash (a traceback and "exited with code" in the
  log, bounded candidates but no classification for that round). They are GCA_046129655.1, GCA_963082875.1,
  GCF_963514075.1 and GCF_963662255.1. A run should fail when a round fails.

**What already works.** On the five panel genomes with a RepeatMasker-based reference, LTR_peel found 1.4 to 5.6
times as many reference elements as EDTA (stickleback 1,023 against 710 of 1,167, torafugu 224 against 132 of 291,
zebra finch 1,231 against 360 of 2,015, chicken 231 against 67 of 555, bat 813 against 146 of 1,518). Median boundary
offsets of matched elements were within 2 bp at both ends in all five.

## The test panel and how runs were scored

### Genomes

| Genome | Assembly | Group | Size (Mb) | Protein set | Reference | Reference elements | Cores |
|---|---|---|---|---|---|---|---|
| Human, chr17 to 22, X, Y | GCA_009914755.4 (T2T-CHM13v2.0) | mammal | 606 | human | curated-library RepeatMasker track | 4,706 | 14 |
| Egyptian rousette bat | GCF_014176215.1 | mammal | 1,917 | human | RepeatModeler-library RepeatMasker track | 1,518 | 24 |
| Chicken | GCF_016700215.2 | bird | 1,064 | chicken | RepeatModeler-library RepeatMasker track | 555 | 16 |
| Zebra finch | GCA_048771995.1 | bird | 1,155 | chicken | RepeatModeler-library RepeatMasker track | 2,015 | 16 |
| Three-spined stickleback | GCA_964276395.1 | fish | 518 | zebrafish | RepeatModeler-library RepeatMasker track | 1,167 | 12 |
| Torafugu | GCA_901000725.3 | fish | 389 | zebrafish | RepeatModeler-library RepeatMasker track | 291 | 10 |
| Dalmatian pelican | GCA_030463565.1 | bird | 1,331 | chicken | EDTA intact LTR elements | 839 | 18 |
| Kakapo | GCF_004027225.2 | bird | 1,163 | chicken | EDTA intact LTR elements | 1,268 | 16 |
| *Aplidium turbinatum* | GCA_918807975.1 | tunicate | 613 | *Ciona* | EDTA intact LTR elements | 2,541 | 13 |

The first six score recall against elements rebuilt from RepeatMasker tracks. The last three were masked in
production and have no usable RepeatMasker reference, so they are used only for the mask-and-rerun and family tests,
scored against EDTA intact elements. The human subset is eight whole chromosomes (CP068261.2 to CP068255.2 and
CP086569.2), chosen to include satellite-rich and gene-rich sequence at a third of the cost of the genome.

### Reference elements

Reference elements were rebuilt from RepeatMasker annotation by `scripts/rm_bench.py`. The tracks come from the UCSC
GenArk hub of each assembly (`hgdownload.soe.ucsc.edu/hubs/<GCx>/<nnn>/<nnn>/<nnn>/<accession>/`). Each hub has a track
made with the curated library (`*.repeatMasker.out.gz`) and one made with the assembly's own RepeatModeler library
(`*.repeatModeler.out.gz`, library in `*.rmsk.customLib.fa.gz`).

- **Curated-library tracks (human).** Fragments are chained by RepeatMasker ID, family and strand. An element is two
  LTR chains of the same or a compatible family on the same strand, each at least 50 bp, with 0 to 25 kb between
  them and at least 200 bp of internal hits (names ending in `-int`, `-I` and similar) of the same class in between.
- **RepeatModeler-library tracks (the five other genomes).** De novo families have no separate LTR and internal
  names. An element is two chains of the same family and strand that cover the same interval of the consensus (the
  direct repeat, 100 to 3,000 bp) at the outer edge of both chains, with LTR-class annotation over at least 200 bp
  and at least half of the span between them, no other hit of the family just outside the element and no third copy
  inside it (guards against tandem arrays). A single chain that covers both terminal direct repeats of a consensus
  holding a whole element is also accepted (`scripts/lib_struct.py` finds those repeats).
- Only these "strict" elements are scored. The tables in `refs/` also hold a "loose" set (two full-length LTRs of one
  family 1 to 15 kb apart without internal support) that was not used.
- The class of an element is its RepeatMasker LTR superfamily. Its age is `div_mean`, the length-weighted mean of the
  RepeatMasker divergence of its two LTRs from the family consensus, in percent. It is not the divergence between
  the two LTRs.
- The curated tracks of chicken and zebra finch hold almost no LTR annotation (31 kb and 10 kb), which is why the
  RepeatModeler-library tracks are used. The bat also has a curated-library reference (4,225 elements,
  `refs/GCF_014176215.1.curated.ref_elements.tsv.gz`), used only for the baseline figure above.

The tables in `refs/` were made as follows. `rm_bench.py` also scores an LTR_peel GFF3 against the elements, so it
needs one. The columns of that comparison were dropped from the tables kept here, which leaves 38 columns that
describe the element (position, the two LTRs, class, family, divergence, internal support and quality flags).

```bash
# RepeatModeler-library track (bat, chicken, zebra finch, stickleback, torafugu)
python3 scripts/lib_struct.py <acc>.rmsk.customLib.fa.gz -o <acc>.lib_struct.tsv
python3 scripts/rm_bench.py --acc <acc> --track rmod --rm-out <acc>.repeatModeler.out.gz \
  --lib-struct <acc>.lib_struct.tsv --peel-gff <calls.gff3> --peel-tsv "<prefix>_depth*_clean_ltr.tsv" --prefix <out>
# curated-library track (human, bat curated)
python3 scripts/rm_bench.py --acc <acc> --track rmsk --rm-out <acc>.repeatMasker.out.gz \
  --peel-gff <calls.gff3> --peel-tsv "<prefix>_depth*_clean_ltr.tsv" --prefix <out>
```

The human table holds the rows of the eight chromosomes of the subset, taken from a run on the whole-genome track.

### Scoring one run

- **Found.** A reference element is found when a final LTR_peel call overlaps it by at least 80% of the longer of the
  two (`scripts/score_refs.py`, `scripts/fate.py`). Strand is ignored. Recall is the share of reference elements
  found, overall and in bins of `div_mean` (0 to 5, 5 to 10, 10 to 15, 15 to 20, 20 and above).
- **Where the others were lost.** `scripts/fate.py` follows each reference element through the working tables of the
  run (raw caller output, length filter, sdust, bounded candidates, classification, round output, pooled calls,
  family check, final GFF3) and reports the last step that still held a matching candidate and the reason it was
  dropped. Three reasons are used below. "No candidate" means no caller proposed it. "Unclassified" means a bounded
  candidate matched it but had no protein hit, no TSD and no pass-2 match. "False family" means the family check
  removed it.
- **How a call was admitted.** For every final call the script records its evidence, which is `hmm` (classified as
  LTR by the protein models), `tsd`, `pass2`, combinations of these, or `weak_hmm` (only a hit below threshold).
- **What RepeatMasker says about a call.** Each LTR of a call gets the broad class (LTR, LINE, SINE, DNA, Unknown,
  none and so on) that covers most of its base pairs in the same track the reference was built from. In the tables
  "LTR" means both LTRs are labelled LTR, and "LINE" means at least one LTR is labelled LINE. These labels are the
  only precision measure here. They are weaker in the five genomes scored with RepeatModeler libraries, where many
  real LTR families are labelled Unknown, so compare LINE counts across genomes, not LTR shares.
- **EDTA-based recall** (mask-and-rerun and family tests, `scripts/purge_eval.py`) counts an EDTA intact LTR element
  as found when a call overlaps at least 80% of both.

### How runs were made

Every run used the production flags plus two more, on one node of a shared cluster with the genome copied to local
disk.

```
ltr_peel --genome <fasta> --proteins <proteins> --threads <cores> --out_prefix <ACC>_LTRs \
  --strand-recovery sensitive --mutation-rate 2.2e-9 --no-plots --fp-mask-threshold 1 --keep-intermediates
```

`--fp-mask-threshold 1` gives one detection attempt with no genome masking. The family check still runs and still
removes the members of false families from the output. Run times are single runs on shared nodes, where identical
jobs can differ severalfold, so read them as rough.

## Variants

Each variant is a copy of the code at fa36482 with one or more patches, switched on by environment variables so that
one code copy could serve several runs.

| Variant | Adds to the previous line | Switch |
|---|---|---|
| `base` | current code | |
| `sens` | looser caller seeds, on `base` | `LTR_PEEL_SIMILAR=60 LTR_PEEL_XDROP=30 LTR_PEEL_LTRF_P=15` |
| `flall` | FastLTR on every chunk, on `base` | `--fastltr all` |
| `trf` | long-unit tandem mask, whole TRF rows, on `base` | `LTR_PEEL_TRF_LONG_PERIODIC=0 LTR_PEEL_WEAK_LTR_ONLY=0` |
| `trf2` | the same mask limited to the parts that really repeat (first version, stickleback only) | no switch |
| `trfsens`, `trfflall` | `trf` plus `sens`, `trf` plus `flall` (human only) | those of `trf` with those of `sens` or `flall` |
| `ovl` | `trf` plus the LTRharvest overlap fix | those of `trf` with `LTR_PEEL_OVL_PARTNERS=2` |
| `v3noovl` | final tandem mask, weak-hit rule, FastLTR on every chunk | `--fastltr all` |
| `v3` | `v3noovl` plus the LTRharvest overlap fix | `LTR_PEEL_OVL_PARTNERS=2` |
| `v4` | `v3` plus LTR-only pass-2 targets | `TESORTER2_SRC=<patched TEsorter2>` |

`patches/ltr_peel_detect.patch` and `patches/ltr_peel_driver.patch` turn fa36482 into the code of `v3noovl`, `v3` and
`v4`. `patches/tesorter2_pass2_ltr_targets.patch` is the TEsorter2 change of `v4`. Applied with `patch -p1`, they give
files identical to the ones that were run. The earlier variants were run from earlier code copies that are not kept.
The switches in the table make the patched code behave as those copies did. `trf2` was a first version of the
periodic mask, which the final version replaced.

## Results, one change at a time

All runs are in [tables/runs.tsv](tables/runs.tsv). Recall is in percent of reference elements. "Timeouts" counts
chunks on which LTRharvest or LTR_FINDER hit the 300 s cap, summed over rounds.

| Genome | Variant | Recall | Run time | Timeouts | Calls |
|---|---|---|---|---|---|
| Human subset | base | 20.8 | 2:42:29 | 293 | 1,603 |
| | trf | 20.5 | 0:43:41 | 8 | 1,623 |
| | trfsens | 20.9 | 1:46:43 | 26 | 1,748 |
| | trfflall | 33.9 | 0:49:57 | 8 | 2,804 |
| | ovl | 29.2 | 1:02:25 | 8 | 3,587 |
| | v3noovl | 33.9 | 0:55:27 | 21 | 2,414 |
| | v3 | 30.4 | 1:07:28 | 22 | 3,052 |
| | v4 | 38.5 | 1:09:52 | 21 | 3,735 |
| Bat | base | 53.6 | 0:13:35 | 0 | 2,305 |
| | sens | 55.1 | 0:20:09 | 1 | 2,334 |
| | flall | 56.9 | 0:17:38 | 0 | 2,830 |
| | trf | 53.6 | 0:13:13 | 0 | 2,286 |
| | ovl | 57.7 | 0:19:35 | 0 | 3,216 |
| | v3noovl | 57.4 | 0:17:03 | 0 | 1,805 |
| | v3 | 58.6 | 0:21:06 | 0 | 2,060 |
| | v4 | 58.9 | 0:21:35 | 0 | 2,495 |
| Chicken | base | 41.6 | 1:26:04 | 123 | 2,031 |
| | trf | 44.1 | 0:31:12 | 3 | 1,706 |
| | v3 | 43.2 | 0:45:29 | 8 | 1,894 |
| | v4 | 50.8 | 0:46:50 | 8 | 2,419 |
| Zebra finch | base | 61.1 | 2:16:30 | 186 | 5,302 |
| | trf | 59.8 | 1:04:36 | 51 | 5,125 |
| | ovl | 64.8 | 1:20:39 | 59 | 6,774 |
| | v3 | 65.5 | 1:23:47 | 62 | 7,065 |
| | v4 | 66.5 | 1:33:43 | 74 | 7,522 |
| Stickleback | base | 87.7 | 1:56:05 | 52 | 3,419 |
| | trf | 86.0 | 0:45:38 | 7 | 3,252 |
| | trf2 | 87.7 | 0:49:45 | 8 | 3,383 |
| | v3 | 88.0 | 0:54:58 | 7 | 3,635 |
| | v4 | 88.3 | 0:55:34 | 7 | 3,937 |
| Torafugu | base | 77.0 | 1:37:30 | 71 | 1,787 |
| | trf | 75.6 | 0:56:01 | 9 | 1,766 |
| | ovl | 78.4 | 1:06:15 | 10 | 2,058 |
| | v3 | 79.4 | 1:05:40 | 11 | 1,981 |

Human recall by class in four variants ([tables/human_recall_by_class.tsv](tables/human_recall_by_class.tsv)). Five
Gypsy elements, none of them found, are not shown.

| Class | Reference elements | base | v3noovl | v3 | v4 |
|---|---|---|---|---|---|
| ERVL-MaLR | 2,757 | 18.5 | 36.8 | 26.9 | 39.9 |
| ERV1 | 1,283 | 25.8 | 30.4 | 36.0 | 38.0 |
| ERVL | 509 | 10.6 | 15.1 | 20.0 | 20.2 |
| ERVK | 152 | 53.9 | 74.3 | 82.2 | 82.2 |

### 1. Mask-and-rerun and the family test

**What was checked.** Three genomes that were masked in production (tunicate, kakapo, pelican) were rerun with
`--fp-mask-threshold 1`. `scripts/purge_eval.py` then recomputed the family test from the working tables and scored
four outcomes against EDTA intact LTR elements. They are the production result, the one-pass run as it came out
(false families removed, no mask), the one-pass run with nothing removed, and the one-pass run with a different
family rule. Under that rule a family of at least 10 members is false only if fewer than 30% of its members have a
TSD **and** fewer than 30% have their own LTR retrotransposon protein domain.

| Genome | EDTA elements | Production run | One pass, current test | One pass, nothing removed | One pass, new rule |
|---|---|---|---|---|---|
| Tunicate | 2,541 | 64.7 (6,526 calls) | 96.6 (8,432) | 98.5 (10,355) | 98.1 (7,428) |
| Kakapo | 1,268 | 19.6 (1,178) | 81.3 (2,647) | 93.5 (4,036) | 93.5 (3,841) |
| Pelican | 839 | 5.8 (1,424) | 85.1 (2,455) | 90.5 (3,451) | 89.5 (2,579) |
| Chicken, v3 run | 241 | 91.3 (2,045) | 89.6 (1,901) | 95.0 (2,641) | 95.0 (2,296) |
| Zebra finch, v3 run | 766 | 95.4 (5,327) | 96.5 (7,102) | 97.4 (7,822) | 97.3 (6,654) |

The production runs of the tunicate, kakapo and pelican went through mask-and-rerun. Those of chicken and zebra
finch did not, and these two rows show the family rule on the `v3` runs. Call counts are rows of the final tables.
They can be up to 1% higher than in the per-variant table above, which counts calls traced to a candidate.

**Result.**
- Dropping the mask recovers most of the loss. Calls with their own protein domain went from 249 to 1,415 in the
  pelican, 572 to 2,013 in kakapo and 2,866 to 4,396 in the tunicate.
- The current family test still removes real families in one pass (kakapo 81.3% against 93.5% with nothing removed).
  The new rule keeps them (93.5%) and removes more of the families that have neither TSDs nor domains. In the
  tunicate it flags 71 families with 2,805 members where the current test flags 46 with 1,812, and recall is higher.
- The current test is unstable. In chicken the reference elements lost to it were 2.3% in `base`, 7.4% in `v3` and
  0.2% in `v4`, because a small change upstream changes which families reach 10 members and how they cluster.
- Under the new rule the false fraction still exceeds 10% in some genomes (tunicate 27%, pelican 16 to 22%, zebra
  finch `v3` 11%), because domain-less tandem families are numerous. The mask trigger therefore has to go, not only
  the rule. Full numbers are in [tables/family_test_scenarios.tsv](tables/family_test_scenarios.tsv) and
  [tables/family_test_fp_fraction.tsv](tables/family_test_fp_fraction.tsv).

### 2. A tandem mask for long-unit satellites

**Why.** Caller timeouts cluster in satellite arrays with units far longer than the 10 bp the pre-mask covers.

**What was built.** A second TRF-mod pass per chunk (`-a 2 -b 7 -g 7 -s 50 -p 2000`, 120 s limit) keeps arrays with
at least 5 copies and 1,000 bp and adds them to the pre-mask. The first version (`trf`) masked each TRF row whole.
The final version masks only the parts of a row that repeat at the row's period. The row is cut into 50 bp windows,
a window repeats when at least 60% of its bases equal the base one period away (best of a few lags around the
period, looking left and right), stretches of 500 bp or more that do not repeat are left unmasked, the mask stops one
window short of each such stretch, and 20 bp are trimmed from both ends of every masked piece.

**Result.**
- Speed (`base` against `trf`). Human 2 h 42 min to 44 min with timeouts down from 293 to 8, chicken 86 to 31 min (123 to 3), zebra finch
  2 h 16 min to 1 h 05 min (186 to 51), torafugu 97 to 56 min (71 to 9), stickleback 1 h 56 min to 46 min (52 to 7),
  pelican 1 h 40 min to 37 min (81 to 8) with identical EDTA recall. The bat, with 0.5 Mb of such arrays, is unchanged.
- The whole-row version loses elements. Recall fell in stickleback (87.7 to 86.0), zebra finch (61.1 to 59.8) and
  torafugu (77.0 to 75.6). TRF reports rows that run straight across an element inserted into an array, so the
  element is masked with the array. About 20 stickleback elements and about 20 zebra finch ERVK were lost this way.
- The periodic version does not. Stickleback `trf2` has the recall of `base` (87.7). It leaves about 15% of the row
  span unmasked (human 55.3 Mb masked against 63.8 Mb, zebra finch 36.1 against 44.2 Mb).
- The trims matter. Without them the mask cut 13 bp into the LTR of an element next to an array, and TRF rows
  overrun array ends by 1 to 3 bp, which destroys TG..CA ends and TSDs.

### 3. FastLTR on every chunk

`--fastltr all` is an existing option. On the human subset it took recall from 20.5 to 33.9 (`trf` to `trfflall`) for
6 more minutes, and in the bat from 53.6 to 56.9 for 4 more minutes. FastLTR proposed 48,992 candidates in human
round 1 where LTRharvest and LTR_FINDER together proposed 26,095. The share of reference elements with no candidate
fell from 61% to 31% at 10 to 15% divergence and from 76% to 50% at 15 to 20%. It was not run alone on birds or
fishes.

### 4. Weak protein hits count only when the best model is an LTR model

**What was checked.** For calls admitted on a weak hit alone, the order of the best-scoring protein model against
the RepeatMasker label of the call ([tables/weak_hits.tsv](tables/weak_hits.tsv), from the `ovl` runs).

| Genome | Best model | Calls | Both LTRs labelled LTR | An LTR labelled LINE |
|---|---|---|---|---|
| Bat | LINE | 1,336 | 20 | 1,246 |
| Bat | LTR | 163 | 58 | 38 |
| Human subset | LINE | 839 | 38 | 480 |
| Human subset | LTR | 254 | 55 | 22 |
| Zebra finch | LINE | 210 | 28 | 139 |
| Zebra finch | LTR | 453 | 125 | 51 |
| Torafugu | LINE | 122 | 0 | 41 |
| Torafugu | LTR | 213 | 6 | 21 |

**Result.** With the rule on, weak-hit calls fell from 1,222 to 166 in the bat and from 527 to 142 in human
(`flall` or `trfflall` against `v3noovl`), and recall did not fall (bat 56.9 to 57.4, human 33.9 to 33.9). In chicken
weak-hit calls went from 761, of which 68% touch a LINE, to 163.

### 5. LTRharvest keeps one pair per chain of overlapping pairs

**The problem.** `gt ltrharvest` runs with `-overlaps best` by default. Among overlapping candidate pairs it reports
only the most similar one, and "overlapping" is transitive. All pairs connected through overlaps form one chain and
one pair survives. This was checked on 5 Mb of human chrX, where the pairs reported with `-overlaps best` were
exactly the best pair of each connected group of the pairs reported with `-overlaps all` (108 of 108). With the
permissive settings LTR_peel uses, one chain spans tens of kilobases in repeat-dense sequence, and a real element
loses to a SINE, LINE or tandem pair that overlaps it. In single-round tests on 5 Mb regions LTRharvest proposed 3 of
23 reference elements in human, 122 of 270 in zebra finch, 11 of 27 in torafugu and 40 of 142 in chicken.

**What was built.** LTRharvest runs with `-overlaps all` and its output is thinned. The pair `-overlaps best` would
have reported is always kept. LTR intervals are grouped into loci (reciprocal overlap of at least 50%). One more pair
is kept for every pair of loci whose two loci each pair with at most 2 other loci, choosing the longest and then most
similar LTRs. A real element is a local two-copy repeat, while SINE, LINE and tandem units pair with many neighbours.
In the same regions this proposed 11 of 23, 202 of 270, 27 of 27 and 107 of 142 reference elements.

**Result in full runs (`trf` against `ovl`).** Human 20.5 to 29.2, zebra finch 59.8 to 64.8, torafugu 75.6 to 78.4,
bat 53.6 to 57.7. Reference elements with no candidate at 10 to 15% divergence fell from 61% to 18% in human, 30% to
14% in zebra finch, 26% to 12% in torafugu and 20% to 10% in the bat. LTRharvest candidates in round 1 rose from
12,275 to 99,920 in human and from 31,031 to 76,578 in zebra finch, and run time by 19 and 16 minutes.

**The catch.** Combined with FastLTR on every chunk, the fix made human recall worse (`v3` 30.4 against `v3noovl`
33.9). The next section explains why and fixes it. The two changes have to go in together.

### 6. Pass-2 targets limited to LTR-classified elements

**What went wrong.** 311 human reference elements found by `trfflall` were dropped as unclassified in `v3`, 303 of
them ERVL-MaLR. All had been admitted by pass 2. TEsorter2 uses every candidate with any protein hit as a pass-2
target, including candidates classified as LINE and candidates with only a weak hit, and those are never queries. The
overlap fix adds thousands of long LTRharvest pairs that carry an L1 fragment. In human round 1 the target pool grew
from 6,321 to 21,257 sequences, of which 13,637 were classified in a non-LTR order and 5,276 had only weak hits.
minimap2 reports at most 100 secondary alignments per query, and only those scoring at least 30% of the best one
(`-N 100 -p 0.3`). A real element now aligns best to a long LINE-labelled candidate that overlaps its own locus,
which fails the coverage rule, and that hit pushes the true relatives off the list.

**Checked offline.** The 311 lost elements were realigned with the pipeline's minimap2 settings. Against the `v3`
pool 95 passed the rule. With targets overlapping the element's own locus removed, 208. With LTR-classified and
TSD-bearing targets only, 285. With both, 301. Raising the limits instead (`-p 0.05 -N 1000`) gave 194 at several
times the alignment output.

**What was built.** In TEsorter2 `blast_pass2.py`, targets are the sequences classified in the LTR order (plus the
TSD-bearing seeds LTR_peel adds). Sequences classified in another order are in neither pool. Sequences with only
weak hits become queries.

**Result (`v3` against `v4`).** Human 30.4 to 38.5, zebra finch 65.5 to 66.5, stickleback 88.0 to 88.3, bat 58.6 to
58.9, chicken 43.2 to 50.8. Most of the chicken gain is the family test no longer discarding one family (section 1),
not this change. Unclassified reference elements in human fell from 22.9% to 14.6%.

**The cost.** Calls admitted by pass 2 rose from 271 to 777 in the bat and the share touching a LINE from 32% to
65%. The LINE-labelled targets had been keeping L1 pairs out as a side effect. The next section isolates where the
LINE calls enter.

### 7. Similarity to an element that has only a TSD

**What was checked.** Final calls were split by how they were admitted (`scripts/anchor_table.py`,
[tables/admission_routes.tsv](tables/admission_routes.tsv)). For calls admitted by pass 2 the table looks at the
element they were matched to (the anchor). TSD-only elements, as calls and as anchors, are split by whether the
element ends in TG..CA. Counts are for `v4`, as calls, then those with both LTRs labelled LTR, then those with an LTR
labelled LINE.

| Genome | Similar to a TSD-only anchor with TG..CA | Similar to a TSD-only anchor without | TSD-only call with TG..CA | TSD-only call without |
|---|---|---|---|---|
| Human subset | 905 (770 LTR, 10 LINE) | 789 (298 LTR, 95 LINE) | 324 (188, 19) | 550 (59, 87) |
| Bat | 58 (33, 2) | 625 (13, 492) | 115 (49, 21) | 302 (17, 182) |
| Chicken | 249 (11, 53) | 304 (5, 98) | 256 (12, 30) | 267 (13, 127) |
| Zebra finch | 735 (211, 39) | 1,960 (230, 229) | 862 (507, 49) | 728 (196, 81) |
| Stickleback | 383 (5, 61) | 474 (12, 37) | 562 (20, 101) | 186 (8, 24) |

Calls matched to an anchor with a protein domain are clean in the mammals (bat 46 LTR and 1 LINE of 60, human 16 LTR
and 0 LINE of 18).

The `all` rows of the table file count the reference elements credited to a call that has a candidate record. That
is one or two fewer per run than the number found in zebra finch, and equal in the other genomes.

**What a filter would cost.** Recall of `v4` if calls matched to a TSD-only anchor without TG..CA were removed, and if
TSD-only calls without TG..CA were removed as well. These are upper bounds on the loss, because an element could
match another anchor instead.

| Genome | v4 | Anchors must have TG..CA | Anchors and TSD-only calls must have TG..CA |
|---|---|---|---|
| Human subset | 38.5 (3,735 calls) | 34.3 (2,946) | 33.5 (2,396) |
| Bat | 58.9 (2,495) | 58.3 (1,870) | 57.9 (1,568) |
| Chicken | 50.8 (2,419) | 50.6 (2,115) | 50.6 (1,848) |
| Zebra finch | 66.5 (7,522) | 64.4 (5,562) | 58.8 (4,834) |
| Stickleback | 88.3 (3,937) | 87.9 (3,463) | 87.7 (3,277) |

**Result.** The route is nearly all L1 in the bat (492 LINE against 13 LTR) and mostly real in human (298 LTR
against 95 LINE), where old MaLR anchors have lost their TG..CA ends. A hard filter is right for one genome and wrong
for the other. Marking these calls as the lowest confidence tier, so that a user can drop them per genome, fits a
sensitivity-first tool better.

**A LINE veto that does not work.** Vetoing a pass-2 call that also matches a LINE-classified candidate was tried on
the pass-2 calls admitted in round 1 of the `v4` runs (732 of the 777 in the bat). With the pass-2 rule itself it
removes 5 of those 732. Loosened to "half of the call aligns to
a LINE-classified candidate" it removes 229 of 490 LINE calls in the bat but also 52 of 92 LTR calls, and in human
591 of 640 LTR calls. LINE-classified candidates are long pairs that contain MaLR and other LTR copies beside the L1
piece, so they are not usable as a LINE library. A veto would have to use the region of the protein hit only.

### 8. GyDB labels for retroviral genera

Final elements of every run were reclassified with TEsorter2 against GyDB (`-d gydb`, protein models only). For calls
whose two LTRs RepeatMasker places in one LTR class, the GyDB genus agrees with that class as follows
([tables/gydb_vs_repeatmasker.tsv](tables/gydb_vs_repeatmasker.tsv), `v4` runs).

| GyDB genus | Expected RepeatMasker class | Human subset | Bat |
|---|---|---|---|
| Gammaretrovirus | ERV1 | 385 of 393 (98%) | 641 of 651 (98%) |
| Betaretrovirus | ERVK | 121 of 139 (87%) | 199 of 206 (97%) |
| Spumaretrovirus | ERVL | 23 of 25 (92%) | 52 of 52 (100%) |
| Epsilonretrovirus | ERV1 | 18 of 34 (53%) | 19 of 25 (76%) |
| All four | | 547 of 591 (92.6%) | 911 of 934 (97.5%) |

Calls whose two LTRs fall in different classes are left out, as are 6 bat spumaretrovirus calls that RepeatMasker
labels LTR without a superfamily. GyDB gave a label to 724 of 3,735 human calls and 1,134 of 2,495 bat calls, and a
retroviral genus to 689 and 1,104 of them. REXdb labels 626 and 1,056 calls `LTR/Retrovirus/unknown`, with no genus. LTR_peel's classification step reads the REXdb tables, so the GyDB result has to be merged in.

### 9. Looser caller seeds were not worth it

LTRharvest `-similar 60 -xdrop 30` with LTR_FINDER `-p 15` gained 1.5 points in the bat for 48% more time (`sens`) and
0.4 points in human for 2.4 times the time and three times the timeouts (`trfsens`). Old elements are not missed for
lack of seeds. They are missed because of the overlap rule (section 5) and the evidence gate.

### 10. Admitting old families by family support (analysis only)

**Idea.** After `v4`, 14.6% of human reference elements still have a matching candidate that is dropped as
unclassified. Such elements have no protein hit and no TSD, but they have relatives. A candidate could be admitted
when at least K other candidates match it over the LTR and over the internal region.

**What was checked.** On the `ovl` runs of human and bat, all bounded candidates were aligned to each other
(minimap2 2.31, index `-k13 -w5`, mapping `-D -P -m30 -r2000 -e0` with `-f1000` in human and `-f300` in the bat, no
base-level alignment). A partner supports a candidate when the alignment covers at least half of the shorter LTR and
at least X of the shorter internal region (`scripts/family_support_eval.py`,
[tables/family_support.tsv](tables/family_support.tsv)). Two guards were added after looking at the human data. Of
the partners whose LTR aligns, at least 20% must also align over the internal region (L1 pieces had a median of 7%,
real LTR pairs 78%). Supporters must be at least 5% diverged from the candidate, which removes segmental
duplications. These are the options `--min-spec 0.2 --min-dv 0.05` of the script and the `guarded_*` rows of the
table. The suffix of a row name (`f1000`, `f300`) is the minimap2 `-f` setting.

| Setting, X = 0.5 | Reference elements rescued | Recall gain (points) | Loci admitted | LTR / LINE / SINE (% of loci) |
|---|---|---|---|---|
| Human, calls made by the current rules | | | | 44 / 19 / 22 |
| Human, no guards, K = 1 | 854 of 1,019 | 18.1 | 6,890 | 23 / 33 / 32 |
| Human, no guards, K = 3 | 766 | 16.3 | 3,732 | 33 / 43 / 8 |
| Human, guards, K = 2 | 751 | 16.0 | 2,191 | 49 / 11 / 12 |
| Human, guards, K = 3 | 725 | 15.4 | 1,900 | 54 / 11 / 6 |
| Human, guards, K = 5 | 661 | 14.0 | 1,641 | 58 / 11 / 4 |
| Bat, calls made by the current rules | | | | 36 / 50 / 1 |
| Bat, no guards, K = 3 | 77 of 157 | 5.1 | 2,459 | 13 / 77 / 1 |
| Bat, guards, K = 3 | 54 | 3.6 | 1,017 | 11 / 68 / 1 |

**Result.** With guards and K = 3 the rule would take human recall from 29.2% to about 44.6% and admit loci that are
more often LTR-class than today's calls. It rescues 82% of the lost MaLR, 57% of ERV1 and 33% of ERVL, and 74 to 84%
of lost elements between 5 and 20% divergence. In the bat it admits mostly L1. With the guards at K = 3, raising
X from 0.3 to 0.8 moves the LTR share of admitted human loci from 50% to 56% and the LINE share from 19% to 6%, and
rescues 623 elements where X = 0.3 rescues 761. K mainly removes SINE pairs.

**Why it is not ready.** L1 pieces whose internal region is also L1 are the main false admissions, followed by
long-unit satellites that the tandem mask misses (beta satellite on chrY) and segmental duplications at low K. The
guards were tuned on the data they were scored on. Rescue is an upper bound, since overlap resolution and the family
check were not modelled. LTR lengths of unclassified candidates were taken from the callers.

## What to implement, in order

1. **Remove mask-and-rerun as the default.** Until the code changes, run vertebrates with `--fp-mask-threshold 1`.
   Replace the family test with the TSD-or-domain rule of section 1 and report its verdict as a confidence field.
   Fail the run when a round crashes.
2. **Add the long-unit tandem mask** in its periodic form (`add_long_trf_arrays` and `periodic_segments` in
   `patches/ltr_peel_detect.patch`). Turn the `LTR_PEEL_TRF_*` environment variables into options.
3. **Make `--fastltr all` the default,** or at least the documented setting for animal genomes.
4. **Count a weak hit only when the best model is an LTR model** (`WEAK_LTR_ONLY` in the patch, inside
   `_augment_cls_tsv_with_unknowns`).
5. **Fix the LTRharvest overlap rule and the pass-2 target pool together** (`thin_overlapping_pairs` in the detect
   patch with 2 partner loci, and `patches/tesorter2_pass2_ltr_targets.patch`). Consider also ignoring targets that
   overlap the query's own locus, which the offline test suggests is worth a further few percent.
6. **Record the admission route of every call** (own domain, TSD with or without TG..CA, similarity and to what kind
   of anchor) and derive a confidence tier from it. Decide then whether TSD-only anchors without TG..CA stay targets.
7. **Merge GyDB labels** into the classification for retroviral genera.

Items 1 and 3 need no new code to try. Items 2, 4 and 5 are working prototypes whose test-variant comments and
environment switches should be cleaned up when they are merged.

## What is not solved

- **Old elements without protein domains.** Even `v4` finds 38.5% of curated human elements and 4% of those above
  20% divergence. Family support (section 10) is the most promising route and needs an L1 guard that works in bats.
- **LINE-derived calls.** There is no LINE filter. Section 7 shows where most enter, and that the pipeline's own
  LINE-classified candidates cannot serve as a LINE library.
- **Only intact elements.** No solo LTRs, fragments or family library, so 57 to 93% of LTR-derived sequence is not
  annotated.
- **DIRS, Ngaro and Penelope** are common in fishes and get no label.
- **Later rounds** cost a quarter of the core-hours for 8% of the calls. Not examined here.
- **Calls with almost no internal region** (9% of calls) were not examined here. See [../false_calls/](../false_calls/README.md).

## Limits of this benchmark

- The panel has two mammals, two birds and two fishes with RepeatMasker-based references, and no squamate, amphibian
  or cartilaginous fish. The human result is from eight chromosomes.
- Reference elements are reconstructions from RepeatMasker annotation, not truth. Five genomes use a de novo library,
  where LTR families can be labelled Unknown. Precision is judged only from RepeatMasker labels of the two LTRs.
- Variants are cumulative, so some changes were never run alone on some genomes (FastLTR on every chunk on birds and
  fishes, the final tandem mask on human). `v4` was not run on torafugu.
- The comparison of `v3` and `v4` in chicken is dominated by the family test flipping, not by the pass-2 change.
- Run times are single runs on shared nodes.
- The files of the 5 Mb region tests in section 5 and of the offline checks in sections 6 and 7 were not kept. Their
  numbers are quoted from the session in which they were made.
- The scan tables behind [What the production runs showed](#what-the-production-runs-showed) are not in this
  repository.

## Files in this folder and how to rerun

| Path | Content |
|---|---|
| `patches/ltr_peel_detect.patch`, `patches/ltr_peel_driver.patch` | changes to `src/ltr_peel/detect.py` and `src/ltr_peel/scripts/ltr_peel.sh` against fa36482 (apply with `git apply`) |
| `patches/tesorter2_pass2_ltr_targets.patch` | change to `tesorter2/blast_pass2.py` against TEsorter2 cc9b195 |
| `refs/*.ref_elements.tsv.gz` | reference elements of the six scored genomes (column `ref_set` marks the strict set) |
| `tables/` | frozen results: `runs.tsv`, `human_recall_by_class.tsv`, `family_test_*.tsv`, `admission_routes.tsv`, `weak_hits.tsv`, `gydb_vs_repeatmasker.tsv`, `family_support.tsv`, `genomes.tsv` |
| `scripts/rm_bench.py`, `scripts/lib_struct.py` | build reference elements from a RepeatMasker track |
| `scripts/run_test.sh`, `scripts/submit_test.sh` | run one variant on one genome (Slurm), keeping the working tables |
| `scripts/report_run.sh` | score a finished run (calls `score_refs.py`, `fate.py`, `evidence_rm.py`) |
| `scripts/compare_runs.py`, `scripts/anchor_table.py`, `scripts/weak_hits.py` | tables of sections 2 to 7 |
| `scripts/purge_run.sh`, `scripts/purge_eval.py` | family-test scenarios of section 1 |
| `scripts/family_support_eval.py` | analysis of section 10 |
| `scripts/test_*.py` | pytest tests of the scoring scripts on small synthetic inputs |

Environment variables read by the patched code.

| Variable | Default in the patch | Meaning |
|---|---|---|
| `LTR_PEEL_TRF_MAXPERIOD` | 2000 | longest tandem unit of the second TRF-mod pass, 0 switches the pass off |
| `LTR_PEEL_TRF_LONG_MINCOPY`, `_MINSPAN`, `_TIMEOUT`, `_ARGS` | 5, 1000, 120, `-a 2 -b 7 -g 7 -s 50` | arrays kept, time limit per chunk, TRF-mod scoring |
| `LTR_PEEL_TRF_LONG_PERIODIC` | 1 | mask only the repeating parts of a row, 0 masks whole rows |
| `LTR_PEEL_WEAK_LTR_ONLY` | 1 | weak hits count only when the best model is an LTR model |
| `LTR_PEEL_OVL_PARTNERS` | 0 (off) | LTRharvest `-overlaps all` with thinning, the value is the number of partner loci allowed (2 in the tests) |
| `LTR_PEEL_SIMILAR`, `_SEED`, `_XDROP`, `LTR_PEEL_LTRF_P` | 70, 15, 10, 20 | caller seed settings (section 9) |
| `TESORTER2_PASS2_LTR_TARGETS` | 1 | in the patched TEsorter2, pass-2 targets are LTR-classified sequences only |

To rerun a variant you need a work folder (`PANEL_DIR`) that holds

- `genomes/` (only `human_sub.fa` has to be there, the other genomes are read from the manifest),
- `refs/` with the unpacked reference tables of this folder and the RepeatMasker tracks from the GenArk hubs, as
  `refs/<acc>.repeatModeler.out.gz`, `refs/<acc>.repeatMasker.out.gz` and
  `refs/GCA_009914755.4/GCA_009914755.4.repeatMasker.out.gz`,
- one code copy per variant (`code_base/`, `code_v3/`), made below. `out/`, `results/` and `logs/` are created.

The manifest is a tab-separated table with the accession in column 1, the genome FASTA in column 2 and the protein
FASTA in column 6. Jobs need the LTR_peel conda environment and 60 GB free in `/tmp` on the compute node.

```bash
REPO=/path/to/LTR_peel                           # a clone that contains commit fa36482
BENCH=$REPO/benchmarks/vertebrate_panel
export PANEL_DIR=/path/to/work_folder
export MANIFEST=/path/to/manifest.tsv
export LTR_PEEL_TOOLS_DIR=/path/to/ltr_peel_tools   # TEsorter2 at cc9b195, Kmer2LTR, TRF-mod and the other helpers
export CONDA_SH=/path/to/etc/profile.d/conda.sh CONDA_ENV=ltr_peel
export HUMAN_PROTEINS=/path/to/human_proteins.fa    # only for human_sub

# code copies
git -C $REPO archive fa36482 --prefix=code_base/ | tar -x -C $PANEL_DIR
cp -r $PANEL_DIR/code_base $PANEL_DIR/code_v3
patch -p1 -d $PANEL_DIR/code_v3 < $BENCH/patches/ltr_peel_detect.patch
patch -p1 -d $PANEL_DIR/code_v3 < $BENCH/patches/ltr_peel_driver.patch
mkdir $PANEL_DIR/tesorter2_v4 && cp -r $LTR_PEEL_TOOLS_DIR/TEsorter2/tesorter2 $PANEL_DIR/tesorter2_v4/
patch -p1 -d $PANEL_DIR/tesorter2_v4 < $BENCH/patches/tesorter2_pass2_ltr_targets.patch

# runs, as VARIANT ACC CORES WALLTIME (Slurm). Keep this order, because exported switches reach every later job.
cd $BENCH
scripts/submit_test.sh base GCF_014176215.1 24 1:00:00
CODE=v3 EXTRA="--fastltr all" scripts/submit_test.sh v3noovl GCF_014176215.1 24 1:00:00
export LTR_PEEL_OVL_PARTNERS=2
CODE=v3 EXTRA="--fastltr all" scripts/submit_test.sh v3 GCF_014176215.1 24 1:00:00
export TESORTER2_SRC=$PANEL_DIR/tesorter2_v4
CODE=v3 EXTRA="--fastltr all" scripts/submit_test.sh v4 GCF_014176215.1 24 1:00:00

# scoring, once the runs have finished
scripts/report_run.sh GCF_014176215.1 v4
python3 scripts/compare_runs.py GCF_014176215.1 base v4
python3 scripts/anchor_table.py GCF_014176215.1 v4
BATCH_DIR=/path/to/production_runs EDTA_DIR=/path/to/edta_outputs scripts/purge_run.sh GCA_030463565.1 base
```

`TESORTER2_SRC` is read by unpatched LTR_peel too, so a `base` run submitted after that export would use the patched
TEsorter2. The family test (`purge_run.sh`) needs the production GFF3, the EDTA intact elements and a TRF table of
the genome, and a table of RepeatModeler2 labels of the EDTA elements (`refs/edta_rm2_label.tsv.gz`). None of these
is in this repository. `purge_eval.py` itself runs without the last two (`--trf`, `--rm2-labels`), which only add
columns that this page does not use.

The tests used 47 jobs and 585 core-hours on the shared partition of Anvil (Purdue), of which 492 core-hours are the
34 runs in `tables/runs.tsv`.
