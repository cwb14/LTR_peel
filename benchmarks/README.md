# Benchmarks

Each directory holds one benchmark: a page with its results and how they were made, and the code to rerun it.

**[comparison/](comparison/README.md)** compares LTR_peel 1.0.1 (commit 5042a1e) with eight other LTR retrotransposon
callers (LTR_retriever, LTRharvest, LTR_Finder, Look4LTRs, HiRepEat, HiTE, LTRpred and DANTE_LTR) on simulated genomes
with exact truth, five real genomes scored against curated repeat libraries, two allopolyploids and real insertion
polymorphisms genotyped from long reads. LTR_peel found the most nested and protein-less elements and, with
DANTE_LTR, the most old ones, while libraries built from the calls of HiTE, LTR_retriever and DANTE_LTR reproduced the
curated annotation best. The page lists every command, dataset, unfinished run and conflict of interest (LTR_peel's
author ran it).

**[fastltr/](fastltr/README.md)** asks whether LTR_peel's FastLTR caller recovers the elements that `--ltr-timeout`
throws away when it stops LTRharvest and LTR_FINDER on slow chunks such as centromeric and rDNA arrays, and what that
costs elsewhere. In chunks where a 30 s cap stopped both callers, the cap alone kept 0 of 97 (*A. thaliana*) and 1 of
76 (rice) curated-supported elements, and the cap with `--fastltr rescue` kept 66 of 97 and 65 of 76. It also scores
elements planted into real arrays, a simulated genome and the human T2T assembly.

**[reboundary/](reboundary/README.md)** measures how well `--reboundary` moves the ends of truncated LTR-RT calls to
their true positions, using two signals the stage never uses: target-site duplications and a curated library. On rice
it changed 1,726 elements, and at 99.5% of the 1,965 new ends that the curated library could judge, the library's
terminus sat exactly there.

**[false_calls/](false_calls/README.md)** asks how many LTR_peel calls in 16 animal genomes are not LTR
retrotransposons, and scores six candidate fixes on the existing calls without changing LTR_peel. Outside annotations
(EDTA and tandem repeats) contradict 21.5% of 101,312 calls, 4.4% of those with their own protein domain and 55.3% of
those without. A tandem test inside the call, an identity floor and one structural mark for calls without a domain
would cut that to 7.2% while keeping 78.0% of calls. The page lists what to implement, in order, and what is untested.

**[vertebrate_panel/](vertebrate_panel/README.md)** records where LTR_peel falls short on 242 animal genomes of the
Vertebrate Genomes Project and how a series of candidate changes performed on nine genomes with reference annotations. The
default mask-and-rerun step fired in 144 of 244 genomes and removed real families, and switching it off raised the
recall of EDTA intact elements from 6% to 85% in a pelican. Five further changes together raised the share of
RepeatMasker-derived reference elements found from 20.8% to 38.5% on eight human chromosomes and by 0.6 to 9.2 points
in bat, chicken, zebra finch, stickleback and torafugu, and cut run time by 31 to 57% on the five satellite-rich
assemblies. None of the changes is in LTR_peel yet. The page holds the patches, the scoring scripts, the reference
elements, what did not work, and an order to implement in.
