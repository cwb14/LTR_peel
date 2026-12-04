# False calls among protein-less elements, and filters that would remove them

How many LTR_peel calls in animal genomes are not LTR retrotransposons, which calls they are, and how well six
candidate fixes would remove them. Nothing in LTR_peel was changed and nothing was rerun. Every test is a rule applied
afterwards to calls that already exist, so this page is a record to implement from, not a description of the tool.

The short version, on 101,312 calls from 16 genomes (LTR_peel 1.0.1, commit fa36482, 2026-12-02).

- 21.5% of all calls are contradicted by outside annotations (10.2 to 51.9% across genomes). Calls with their own
  protein domain are contradicted 4.4% of the time, calls without one 55.3% of the time.
- A tandem test inside the call, an identity floor of 0.85 and one structural mark, the last two asked only of calls
  without a domain, cut that to 7.2% (3.6 to 21.8%) while keeping 78.0% of calls and 99.7% of domain-bearing ones.
- A primer binding site is the most precise mark tested. It is found at the chance rate in the calls that outside
  annotations contradict or cannot place, which suggests nearly all of those are false.

## Genomes

Sixteen VGP assemblies whose LTR_peel runs had finished and that had both reference annotations (a seventeenth, king
vulture, had no EDTA annotation and was left out). All runs used `--proteins`, `--strand-recovery sensitive` and
`--mutation-rate 2.2e-9`. Nine of the sixteen are lacertid lizards, so pooled numbers lean on lizards. Every table
therefore gives the range across genomes as well. The list is frozen in [tables/genomes.tsv](tables/genomes.tsv).

| Species | Group | Calls | Own domain | No domain | Contradicted today (%) | Kept under rule D | Contradicted after D (%) |
|---|---|---|---|---|---|---|---|
| *Corella eumyota* | tunicate | 1,066 | 230 | 836 | 37.1 | 503 | 11.1 |
| *Ascidia mentula* | tunicate | 2,093 | 637 | 1,456 | 23.7 | 1,230 | 11.2 |
| *Clavelina lepadiformis* | tunicate | 1,181 | 363 | 818 | 25.5 | 771 | 13.9 |
| *Ascidiella aspersa* | tunicate | 2,799 | 448 | 2,351 | 32.9 | 1,309 | 9.9 |
| *Syngnathus acus* | fish | 2,133 | 609 | 1,524 | 51.9 | 1,159 | 21.8 |
| *Strix aluco* | bird | 4,056 | 3,076 | 980 | 14.0 | 3,424 | 4.8 |
| *Zootoca vivipara* | lizard | 8,502 | 5,271 | 3,231 | 27.9 | 6,393 | 10.9 |
| *Liasis olivaceus* | snake | 4,125 | 2,346 | 1,779 | 33.9 | 2,726 | 13.5 |
| *Podarcis erhardii* | lizard | 8,549 | 6,074 | 2,475 | 19.6 | 6,925 | 6.3 |
| *Podarcis cretensis* | lizard | 7,835 | 5,299 | 2,536 | 20.9 | 6,133 | 6.5 |
| *Podarcis filfolensis* | lizard | 8,036 | 5,452 | 2,584 | 22.4 | 6,213 | 6.6 |
| *Podarcis pityusensis* | lizard | 9,996 | 7,499 | 2,497 | 16.0 | 8,481 | 5.5 |
| *Podarcis gaigeae* | lizard | 9,809 | 6,090 | 3,719 | 29.5 | 7,035 | 8.4 |
| *Podarcis muralis* | lizard | 8,331 | 5,565 | 2,766 | 22.0 | 6,594 | 8.5 |
| *Candoia aspera* | snake | 12,272 | 10,535 | 1,737 | 10.2 | 11,092 | 3.6 |
| *Podarcis liolepis* | lizard | 10,529 | 7,744 | 2,785 | 14.8 | 9,007 | 6.0 |

Rule D is the combined rule of [section 6](#6-combined-rules).

## How a call is judged

There is no truth set for these genomes. Three signals that LTR_peel never uses stand in for one.

- **EDTA.** Each assembly has an EDTA annotation (`*.EDTA.TEanno.gff3`). For every call, the class that covers most of
  its two LTRs is recorded (LTR, LINE or SINE, TIR or MITE, Helitron, other, or none when no class covers half).
- **TRF.** Each assembly has a tandem repeat table. The share of the call that lies inside arrays with a unit of 50 bp
  or more is recorded.
- **Primer binding site (PBS).** The stretch just inside the 5' LTR that pairs with the 3' end of a tRNA and primes
  reverse transcription. It is measured here for the first time (LTR_peel does not look for it), so it serves both as a
  candidate mark and as a third check. See [section 4](#4-primer-binding-site).

A call is **contradicted** when EDTA labels its LTRs LINE, SINE, TIR, MITE or Helitron, or when half or more of it lies
in tandem arrays. The **strict** version drops the TIR, MITE and Helitron labels, which EDTA assigns unreliably in
animals. Rules are scored on four sets of calls.

| Set | Definition | Calls | Read as |
|---|---|---|---|
| POSD | has its own protein domain and was voted order LTR | 66,575 | likely real, the cost side of a rule |
| NEG | no domain, contradicted | 18,826 | likely false, the benefit side |
| POSN | no domain, EDTA labels the LTRs LTR, not tandem | 8,093 | LTR-derived sequence without genes |
| UNR | no domain, neither of the above | 7,155 | unresolved by EDTA and TRF |

A good rule removes most of NEG and little of POSD and POSN. "PBS-bearing" in the tables is a second cost measure that
does not depend on EDTA, the share of calls with a primer binding site that a rule removes.

## Results

### 1. Protein support and `confidence` each help, and they add up

`confidence` today counts two hallmarks, a target site duplication (TSD) and TG..CA ends. Pooled percentages, with
the range across genomes in brackets.

| Calls | n | Contradicted (%) | Strict (%) | EDTA says LTR (%) | In tandem arrays (%) | With a PBS (%) |
|---|---|---|---|---|---|---|
| own domain, RT and INT | 50,303 | 2.8 (0.0 to 14.1) | 2.1 | 95.2 | 0.9 | 13.3 |
| own domain, 2 or more, not RT and INT | 11,879 | 7.0 (3.7 to 23.3) | 4.0 | 86.5 | 0.8 | 15.5 |
| own domain, 1 | 5,056 | 14.4 (7.1 to 30.7) | 8.0 | 72.2 | 1.5 | 19.1 |
| no domain, 50% or more of family has one | 1,872 | 14.0 (5.4 to 48.9) | 9.9 | 82.1 | 2.3 | 21.7 |
| no domain, under 50% of family has one | 4,559 | 48.3 (6.6 to 91.0) | 43.3 | 49.5 | 32.9 | 16.2 |
| no domain, none in family | 27,643 | 59.2 (31.1 to 76.7) | 44.6 | 15.6 | 28.9 | 2.4 |
| confidence=high | 51,118 | 5.0 (0.9 to 17.9) | 4.0 | 91.5 | 3.1 | 17.0 |
| confidence=medium | 23,739 | 19.2 (7.7 to 52.6) | 13.2 | 66.7 | 8.4 | 8.6 |
| confidence=low | 26,455 | 55.6 (31.2 to 77.9) | 42.6 | 27.6 | 25.0 | 2.1 |
| own domain, confidence=high | 43,753 | 1.4 (0.0 to 7.1) | 1.2 | 98.0 | 1.0 | 16.8 |
| own domain, confidence=medium | 15,236 | 5.0 (2.8 to 18.3) | 3.0 | 88.4 | 0.9 | 11.3 |
| own domain, confidence=low | 8,249 | 19.7 (8.5 to 38.1) | 11.7 | 66.2 | 1.1 | 5.6 |
| no domain, confidence=high | 7,365 | 26.4 (12.4 to 39.8) | 20.5 | 52.8 | 15.7 | 18.6 |
| no domain, confidence=medium | 8,503 | 44.7 (22.7 to 69.1) | 31.4 | 27.7 | 21.8 | 3.9 |
| no domain, confidence=low | 18,206 | 71.8 (36.4 to 85.1) | 56.6 | 10.1 | 35.9 | 0.6 |

What this shows.

- Neither signal is enough alone. A quarter of the `confidence=high` calls without a domain are contradicted, and so is
  a fifth of the `confidence=low` calls with one.
- The amount of protein evidence matters. One domain is five times weaker than RT with INT.
- "Some member of the family has a domain" is not support. It only becomes support when half or more of the family
  has one. Families are 0.75-identity clusters of LTRs, and a tandem array that picks up one stray hit is otherwise
  vouched for.

### 2. A tandem test inside the call

LTR_peel's tandem filter (`tandem_flank_scores` in `src/ltr_peel/flag_fp.py`) asks whether the LTR pair carries on
into the 1 kb flanks. That catches a call cut out of a long array. It cannot catch a call that spans a whole short
array, such as a 1,400 bp pipefish "element" that is 6.4 copies of a 232 bp unit, because its flanks are ordinary
sequence. The tandem repeat mask applied before calling (`--trf-min-copy 40` in `src/ltr_peel/scripts/ltr_peel.sh`)
only covers arrays of 40 or more copies.

The test turns the same k-mer score (`_kmers_found`, imported from LTR_peel unchanged) inwards.

- **internal < 100 bp.** The two LTRs nearly touch, which leaves no room for a primer binding site or genes.
- **f_int.** Share of the internal region's non-overlapping k-mers that occur in the LTRs. In a real element the
  internal region is unrelated to the LTRs. In an array it is more copies of the same unit.
- **f_ltr.** Share of one half of the 5' LTR's k-mers found in its other half. High when the "LTR" is itself several
  units.

Each row gives the share of a set that the test flags. The first column of percentages is its sensitivity for the
target, calls without a domain that TRF places in arrays (9,537 calls). The full grid is in
[tables/tandem_grid.tsv](tables/tandem_grid.tsv).

| Flag when | Calls flagged | No-domain calls in TRF arrays (%) | NEG (%) | POSD (%) | PBS-bearing (%) | POSN (%) | UNR (%) |
|---|---|---|---|---|---|---|---|
| internal<100 | 5,440 | 42.0 (27.4 to 51.9) | 23.8 | 0.2 (max 0.3) | 0.1 | 3.2 | 8.3 |
| k15 f_int>=0.3 | 6,181 | 54.3 (37.0 to 64.5) | 28.5 | 0.1 (max 0.3) | 0.0 | 3.0 | 7.0 |
| k15 f_ltr>=0.3 | 5,772 | 47.8 (40.5 to 63.0) | 25.3 | 0.3 (max 4.2) | 0.1 | 1.8 | 9.6 |
| k15 t0.3, any of the three | 11,033 | 86.5 (76.2 to 92.6) | 47.4 | 0.5 (max 4.4) | 0.1 | 6.4 | 17.3 |
| **k15 t0.3, f_ltr only without a domain** | 10,868 | 86.5 (76.2 to 92.6) | 47.4 | 0.3 (max 0.6) | 0.1 | 6.4 | 17.3 |
| k15 t0.5, f_ltr only without a domain | 9,805 | 79.1 (64.3 to 86.6) | 43.4 | 0.2 (max 0.6) | 0.1 | 5.3 | 14.9 |
| k15 t0.2, f_ltr only without a domain | 11,605 | 90.5 (81.4 to 95.0) | 49.8 | 0.4 (max 0.6) | 0.1 | 7.7 | 19.0 |
| k11 t0.3, f_ltr only without a domain | 11,489 | 90.0 (79.5 to 95.3) | 49.4 | 0.3 (max 0.6) | 0.1 | 7.4 | 19.4 |
| k11 t0.2, f_ltr only without a domain | 12,190 | 92.9 (83.5 to 97.2) | 51.5 | 0.4 (max 0.8) | 0.1 | 8.9 | 21.1 |

What this shows.

- The three parts catch different arrays, and together they find 86.5% of the arrays TRF finds, at a cost of 0.3% of
  domain-bearing calls and 0.1% of PBS-bearing ones.
- f_ltr alone flags up to 4.2% of domain-bearing calls in one genome (pipefish), because some real LTRs contain
  repeated units. Applying it only to calls without a domain removes that cost and loses nothing.
- Of the 177 domain-bearing calls the bold rule flags, 103 have an internal region under 100 bp and none has a PBS.
  They look like two whole elements side by side called as one, so the cost is probably overstated.
- The 1,289 arrays it misses have diverged units (median LTR identity 0.93). Exact 11-mers at a 0.2 threshold recover
  half of them. An alignment in place of exact k-mers would probably recover more. That was not tested.

The bold row is "tandem" in the sections below.

### 3. Rules for calls without a domain

Each row removes calls without a domain when the condition holds. A "mark" is one of a TSD at the called ends, TG..CA
ends, or a PBS.

| Remove when | NEG removed (%) | POSN removed (%) | UNR removed (%) | PBS-bearing removed (%) | Kept | Kept, contradicted (%) | Kept, EDTA says LTR (%) |
|---|---|---|---|---|---|---|---|
| identity<0.85 | 22.5 (3.7 to 60.9) | 4.9 | 9.4 | 1.2 | 28,760 | 50.7 | 26.8 |
| no TSD | 79.2 (64.2 to 88.3) | 45.7 | 65.4 | 20.1 | 10,785 | 36.3 | 40.8 |
| no TSD at the unshifted ends | 87.3 (79.3 to 93.6) | 49.1 | 75.1 | 22.0 | 8,292 | 28.8 | 49.7 |
| no TSD of >=5 bp at the unshifted ends | 93.9 (89.4 to 97.0) | 76.8 | 89.6 | 67.2 | 3,763 | 30.3 | 50.0 |
| ends not TG..CA | 71.8 (48.2 to 85.3) | 25.6 | 49.5 | 8.0 | 14,941 | 35.5 | 40.3 |
| not confidence=high | 89.7 (81.1 to 94.8) | 51.9 | 78.6 | 24.1 | 7,365 | 26.4 | 52.8 |
| no PBS | 99.4 (96.5 to 100.0) | 79.4 | 99.7 | 0.0 | 1,807 | 6.6 | 92.1 |
| no mark | 69.3 (46.4 to 83.0) | 21.8 | 45.8 | 0.0 | 15,973 | 36.1 | 39.6 |
| fewer than 2 marks | 89.5 (81.1 to 94.3) | 48.2 | 78.5 | 5.8 | 7,696 | 25.6 | 54.4 |
| tandem | 47.4 (23.8 to 64.9) | 6.4 | 17.3 | 0.7 | 23,387 | 42.3 | 32.4 |
| tandem or identity<0.85 | 66.2 (51.2 to 77.6) | 10.9 | 24.7 | 1.7 | 18,963 | 33.6 | 38.0 |
| tandem or identity<0.85 or no mark | 85.3 (68.9 to 93.7) | 26.2 | 55.4 | 1.7 | 11,938 | 23.2 | 50.1 |
| tandem or identity<0.85 or <2 marks | 95.8 (89.5 to 97.9) | 49.7 | 83.1 | 6.3 | 6,076 | 13.1 | 67.0 |

What this shows.

- The identity floor is cheap. It removes 22.5% of the contradicted calls for 4.9% of POSN and 1.2% of PBS-bearing
  calls. LTR_peel runs LTR_FINDER with `-M 0.00` and LTRharvest with `-similar 70`, so nothing sets a floor today.
- TG..CA is the better hallmark in these genomes. Asking for it loses 8.0% of PBS-bearing calls. Asking for a TSD loses
  20.1%.
- Short TSDs are real. Of the 1,807 PBS-bearing calls without a domain, 818 have a 4 bp TSD at the called ends, so a
  rule that wants 5 bp or more throws away two thirds of them.
- No rule makes the calls without a domain clean. Even with tandem, identity and two marks, 13.1% of what is kept is
  contradicted. That argues for reporting these calls separately from the rest.

### 4. Primer binding site

The detector takes the last 15 bases of each tRNA gene, adds CCA, and looks for 12 or more matching bases starting
from 2 bp before to 8 bp after the end of the 5' LTR, on the element's strand (both ends when the strand is unknown).
tRNA genes came from GtRNAdb for human, green anole and zebrafish, 1,494 seeds in all. Two controls measure chance,
the same search 100 bp further into the element (decoy) and the search at the wrong end of stranded elements.

| Group | Set | Testable | PBS of 12+ (%) | 14+ (%) | 18 (%) | Decoy (%) | Wrong strand (%) |
|---|---|---|---|---|---|---|---|
| all | POSD k2p<0.05 | 58,589 | 15.4 | 13.6 | 12.6 | 0.1 | 0.0 |
| all | POSD k2p>=0.05 | 7,148 | 6.0 | 5.3 | 4.0 | 0.2 | 0.1 |
| all | POSN | 7,947 | 21.0 | 17.6 | 13.9 | 0.3 | 0.1 |
| all | UNR | 6,912 | 0.3 | 0.1 | 0.1 | 0.1 | 0.1 |
| all | NEG | 18,427 | 0.7 | 0.3 | 0.3 | 0.2 | 0.1 |
| bird | POSD k2p<0.05 | 2,041 | 62.7 | 57.0 | 51.1 | 0.2 | 0.2 |
| bird | POSN | 335 | 31.6 | 28.1 | 21.2 | 0.3 | 0.0 |
| bird | UNR | 197 | 1.5 | 0.5 | 0.0 | 0.0 | 0.0 |
| bird | NEG | 435 | 0.7 | 0.7 | 0.0 | 0.0 | 1.8 |
| fish | POSD k2p<0.05 | 448 | 32.8 | 25.0 | 16.5 | 0.0 | 0.2 |
| fish | POSN | 367 | 46.0 | 33.0 | 23.4 | 0.0 | 0.0 |
| fish | UNR | 140 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| fish | NEG | 992 | 0.7 | 0.4 | 0.4 | 0.2 | 0.0 |
| lizard | POSD k2p<0.05 | 44,764 | 15.1 | 13.4 | 12.7 | 0.1 | 0.0 |
| lizard | POSN | 5,074 | 22.0 | 18.1 | 13.8 | 0.4 | 0.1 |
| lizard | UNR | 3,881 | 0.3 | 0.2 | 0.2 | 0.1 | 0.2 |
| lizard | NEG | 13,074 | 0.7 | 0.3 | 0.3 | 0.2 | 0.1 |
| snake | POSD k2p<0.05 | 10,071 | 5.4 | 5.3 | 5.1 | 0.0 | 0.1 |
| snake | POSN | 663 | 31.1 | 30.9 | 30.2 | 0.0 | 0.0 |
| snake | UNR | 791 | 0.3 | 0.1 | 0.1 | 0.1 | 0.0 |
| snake | NEG | 1,987 | 0.6 | 0.3 | 0.2 | 0.1 | 0.0 |
| tunicate | POSD k2p<0.05 | 1,265 | 23.5 | 14.2 | 7.7 | 0.2 | 0.0 |
| tunicate | POSN | 1,508 | 4.4 | 3.9 | 3.3 | 0.1 | 0.2 |
| tunicate | UNR | 1,903 | 0.2 | 0.0 | 0.0 | 0.1 | 0.0 |
| tunicate | NEG | 1,939 | 0.3 | 0.2 | 0.2 | 0.1 | 0.0 |

What this shows.

- A hit is almost never chance. Both controls sit at 0.0 to 0.4% in the large sets.
- The tRNAs make biological sense. In the owl they are Lys, His, Trp, Ser and Leu, the primers that the retrovirus
  families ERV-K, ERV-H, ERV-W, ERV-S and ERV-L are named for. Snakes use mostly Pro, lizards mostly Ser.
- It is precise and not sensitive. It finds 5% (snakes) to 63% (owl) of young domain-bearing elements, so its absence
  says little. Elements that prime another way are invisible to it.
- The contradicted (NEG) and unresolved (UNR) calls carry a PBS at the chance rate, 0.7% and 0.3%, against 21.0% for
  POSN and 15.4% for young domain-bearing calls. If real elements without genes carry a PBS as often as POSN does, only
  a few percent of NEG and UNR are real. That puts the false calls near 26 thousand of 101 thousand, a quarter.
- As a rescue mark it adds little. Of the 1,807 PBS-bearing calls without a domain, 1,702 already have TG..CA ends or
  a TSD at the called ends. Its value is precision. Calls without a domain that have a PBS are contradicted 6.6% of the
  time, against 26.4% for `confidence=high`.

### 5. Evidence against, already in the tables

- 663 calls (0.65%) were voted a non-LTR order after admission (447 mixture, 185 LINE, 19 Penelope, 9 DIRS, 2 TIR,
  1 Maverick). The LINE calls are contradicted 40.5% of the time and carry a PBS 1.1% of the time. Small, but free to
  remove.
- EDTA labels the LTRs LINE or SINE in 5,446 calls without a domain (16.0%), and in 1,299 with one (1.9%). A screen of
  candidate LTRs against a non-LTR library is the direct fix. It was not run here, because the only library at hand is
  EDTA's own, which would make the check circular.

### 6. Combined rules

Each row keeps a call when the condition holds. "Contradicted" is the share of what is kept. The other columns are
the share of each set that is removed.

| Keep when | Kept | Kept (%) | Kept, contradicted (%) | NEG removed (%) | POSD removed (%) | PBS-bearing removed (%) | POSN removed (%) | UNR removed (%) |
|---|---|---|---|---|---|---|---|---|
| all calls (today) | 101,312 | 100.0 | 21.5 (10.2 to 51.9) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| A own domain only | 67,238 | 66.4 | 4.4 (3.0 to 15.3) | 100.0 | 0.0 | 16.0 | 100.0 | 100.0 |
| A2 own domain or one in the family | 73,669 | 72.7 | 7.4 (3.8 to 20.6) | 86.9 | 0.0 | 5.9 | 53.1 | 97.6 |
| B not tandem | 90,444 | 89.3 | 14.2 (8.6 to 32.2) | 47.4 | 0.3 (max 0.6) | 0.1 | 6.4 | 17.3 |
| C as B, and no-domain calls need identity>=0.85 | 86,020 | 84.9 | 10.8 (4.7 to 31.7) | 66.2 | 0.3 (max 0.6) | 0.3 | 10.9 | 24.7 |
| **D as C, and no-domain calls need 1 mark** | 78,995 | 78.0 | 7.2 (3.6 to 21.8) | 85.3 | 0.3 (max 0.6) | 0.3 | 26.2 | 55.4 |
| D0 as D, but the PBS does not count as a mark | 78,911 | 77.9 | 7.2 (3.6 to 21.7) | 85.3 | 0.3 (max 0.6) | 1.0 | 27.0 | 55.4 |
| E as C, and no-domain calls need 2 marks | 73,133 | 72.2 | 5.1 (3.3 to 13.7) | 95.8 | 0.3 (max 0.6) | 1.0 | 49.7 | 83.1 |
| F as D, and 1-domain calls need 1 mark too | 77,593 | 76.6 | 6.7 (3.1 to 21.5) | 85.3 | 2.3 (max 7.5) | 0.3 | 26.2 | 55.4 |

What this shows.

- Rule D takes the contradicted share from 21.5% to 7.2% and keeps 78.0% of calls. The floor is about 4.4%, the rate
  among domain-bearing calls, some of which is the references' own error.
- Rule B alone, the tandem test, is the safest single change. It removes nearly half of the contradicted calls and
  0.3% of domain-bearing ones.
- D0 needs nothing new. The tandem score, identity, TSD and motif are already computed or one function call away.
- Keeping only domain-bearing calls (A) is cleaner still, and loses 16% of the calls that have a primer binding site.
- Per genome, the contradicted share after D runs from 3.6% (*Candoia aspera*) to 21.8% (pipefish). The table at the
  top has every genome, and [tables/combined_per_genome.tsv](tables/combined_per_genome.tsv) has every rule.

## What to implement, in order

1. **Tandem test inside the call**, beside `tandem_flank_scores` in `src/ltr_peel/flag_fp.py`. Drop a call when its
   internal region is under 100 bp, or 30% of the internal region's 15-mers occur in its LTRs, or (without a protein
   domain) 30% of one half of the 5' LTR's 15-mers occur in the other half. Expected effect is rule B.
2. **Identity floor of 0.85 for calls without a domain.** Leave domain-bearing calls without a floor, since old
   elements with genes are what LTR_peel finds that other tools miss.
3. **One mark for calls without a domain**, a TSD at the called ends or TG..CA ends. Today a TSD at ends shifted by
   1 bp is enough to admit a candidate (`--tsd-pass2` seeding in `src/ltr_peel/detect.py`).
4. **Report the support, and move rather than delete.** Add a column for the kind of protein evidence (RT with INT,
   other, single, none, and the share of the family that has any), fold it into `confidence` (`confidence()` in
   `src/ltr_peel/ends.py` uses TSD and motif only), and write calls that fail rule D to a separate candidates table.
5. **Family support by share.** Count a family as supported when half or more of its members carry a domain.
6. **A PBS column.** It needs a tRNA set, shipped or given with an option. It rescues few calls and is the best single
   sign that a call without genes is real.
7. **Drop or separate calls voted to a non-LTR order.**

## Not tested

- Any of the above inside LTR_peel. Removing calls changes what later rounds mask, so nested elements may shift.
- Plant genomes. The curated-library benchmarks in [comparison/](../comparison/README.md) should be repeated before a
  floor or a mark requirement becomes a default, because plants carry many real elements without genes.
- Extending the false-family test to families under 10 members and to `unknown` labels.
- Calibrating TSDs with decoy boundaries.
- An alignment-based tandem test, and a screen of LTRs against a non-LTR library.

## Run it

Run it in the LTR_peel environment. `bench.py` imports `_kmers_found` from this checkout's
`src/ltr_peel/flag_fp.py` and uses nothing else beyond the standard library.

```bash
# tRNA genes for the PBS search (public files from GtRNAdb)
for u in Hsapi38/hg38 Acaro2/anoCar2 Dreri11/danRer11; do
  curl -sLO "https://gtrnadb.ucsc.edu/genomes/eukaryota/$u-tRNAs.fa"
done

# one row per call (about 5 minutes for the 16 genomes on one core, resumable per genome)
python3 benchmarks/false_calls/bench.py annotate -v \
  --genomes benchmarks/false_calls/tables/genomes.tsv \
  --runs RUNS --ref REF --trna *-tRNAs.fa --out OUT

# the result tables of this page
python3 benchmarks/false_calls/bench.py score \
  --genomes benchmarks/false_calls/tables/genomes.tsv --out OUT --results benchmarks/false_calls/tables

pytest benchmarks/false_calls        # five tests on synthetic sequences
```

`RUNS` holds one finished LTR_peel output directory per accession (the `*_depth*_clean_ltr.tsv` and `.fa` files).
`REF` holds `<accession>/*.EDTA.TEanno.gff3` and `<accession>/satellome/<accession>.trf` (TRF table with the array as
`chrom_start_end` in column 3, start and end in columns 7 and 8, unit length in column 9). `OUT` receives
`per_genome/<accession>.tsv.gz`, one row per call with every measurement used here. `score --k` and `--t` set the
tandem rule used in sections 3 and 6 (default 15 and 0.3).

## What these numbers do not show

- **Truth.** "Contradicted" means EDTA or TRF disagree. EDTA's TIR, MITE and Helitron labels are unreliable in
  animals, which is why the strict column exists. On the strict definition 16.2% of calls are contradicted in place of
  21.5%.
- **That POSN calls are real elements.** EDTA's LTR library is built from LTRharvest and LTR_FINDER candidates, the
  same callers LTR_peel starts from. "EDTA says LTR" means the sequence is LTR-derived. Two solo LTRs of one family
  near each other would qualify. So the POSN cost of a rule is an upper bound on real elements lost.
- **A clean positive set.** 4.4% of domain-bearing calls are contradicted. Some are reference errors and some are
  false calls with a stray protein hit.
- **Balance across animals.** Nine lizards, four tunicates, two snakes, one bird, one fish. The owl and the pipefish
  each stand for a whole class.
- **Tunicate primer binding sites.** No tunicate tRNA set was used, so the detector is weaker there.
- **Exact tRNA names.** The name is that of the first matching gene in three species, and the zebrafish set holds many
  tRNA-like copies. The hit is reliable, the amino acid label less so.
- **Held-out performance.** Thresholds were chosen from a small grid on the same calls they are scored on.
