# LTR_peel

[![CI](https://github.com/cwb14/LTR_peel/actions/workflows/ci.yml/badge.svg)](https://github.com/cwb14/LTR_peel/actions/workflows/ci.yml)
[![container](https://github.com/cwb14/LTR_peel/actions/workflows/docker.yml/badge.svg)](https://github.com/cwb14/LTR_peel/actions/workflows/docker.yml)
[![License: GPL v3](https://img.shields.io/badge/license-GPLv3-blue)](LICENSE)

**Find LTR retrotransposons (LTR-RTs) in plant and animal genome assemblies, including old ones and ones that other
elements have inserted into.**

![LTR_peel in four steps: find, peel nests, clean up, describe](docs/images/workflow.png)

Arcs join the two LTRs of an element. Squares are its target-site duplications (TSDs), the few bases of genome copied
on both sides of an insertion. Black bars are protein domains.

## What it does

Transposable elements often land inside each other, and an element split in two by a later insertion is easy to miss.
LTR_peel finds the intact elements, masks them, and searches again, so each round uncovers the elements underneath. It
searches with established tools (LTRharvest, LTR_Finder and FastLTR), removes false positives, and gives every element
its age, family, strand and nesting depth.

## Install

With **Apptainer**, the usual choice on a cluster (no root needed; `singularity` works the same):

```bash
apptainer pull ltr_peel.sif docker://ghcr.io/cwb14/ltr_peel:latest
./ltr_peel.sif --help
```

With the container, type `./ltr_peel.sif` wherever this page says `ltr_peel`. For a paper, replace `latest` with the
number of the release you used.

With **conda / mamba** (each run fetches a few helper tools, so it needs internet or an
[offline setup](docs/install.md#offline-clusters)):

```bash
git clone https://github.com/cwb14/LTR_peel.git
cd LTR_peel
mamba env create -n LTR_peel -f environment.yml
mamba activate LTR_peel
pip install .
```

Docker, pip, clusters without internet, and help when the container cannot find your genome:
[docs/install.md](docs/install.md).

## Run

**Try it** on *A. thaliana* chromosome 2 (19.7 Mb) with *A. thaliana* proteins:

```bash
curl -LO https://github.com/cwb14/LTR_peel/raw/main/tests/data/Athal_tair10_chr2.fa.gz
curl -LO https://github.com/cwb14/LTR_peel/raw/main/tests/data/Athal.pep.gz
ltr_peel --genome Athal_tair10_chr2.fa.gz --proteins Athal.pep.gz
```

This takes 5-7 minutes with 20 threads and about 9 GB of memory. To see every element, open
`Athal_tair10_chr2_LTRs_plots/Athal_tair10_chr2_LTRs_TEGV.html` in a web browser.

**Your genome:**

```bash
ltr_peel --genome your_genome.fa --proteins related_species.pep.fa --threads 20
```

| Option | What to give it |
|---|---|
| `--genome` | Your assembly as FASTA, plain or `.gz`. The only required option. Give several genomes (`--genome a.fa b.fa`) to name families alike across them. |
| `--proteins` | Proteins of any related species. Recommended, because they keep genes from being called as elements. |
| `--preset animal` | For animal genomes only. On plant-like test genomes it added many false calls, so leave it off for plants ([what it changes](docs/outputs.md#animal-genomes---preset-animal)). |
| `--threads` | CPU threads (default 20). |
| `--mutation-rate` | Your species' rate, in substitutions per site per year. Used only to turn LTR divergence into years. Default 3e-8, a plant rate. |

If a run is interrupted, give the same command in the same folder and it continues where it stopped. Every option:
`ltr_peel --help-all`.

## Outputs

File names start with your genome's name plus `_LTRs` (`<prefix>` below).

| File | What it holds |
|---|---|
| `<prefix>_all_depth_LTR_cleaned.gff3` | every element with its LTRs and protein domains, for a genome browser |
| `<prefix>_depth<N>_clean_ltr.tsv` and `.fa` | a table row and a sequence for each element with N layers of elements nested inside it (depth0: none) |
| `<prefix>_plots/` | PDF figures, and `<prefix>_TEGV.html`, a genome browser page to open in a web browser |

![Three nested elements as the depth FASTA files hold them](docs/images/nesting_depth.png)

Three nested elements on *A. thaliana* chromosome 4. In the FASTA files, the elements nested inside another are masked
by letters (A). Deleting those letters leaves each element's own sequence (B, C), which takes
[one command](docs/outputs.md#42-depthn_clean_ltrfa-format--nested-regions-are-masked).

**Reading the table.** Each row is one element. The columns most people need:

| Column | Meaning |
|---|---|
| `#seq_id` | where and what it is, `chrom:start-end#LTR/superfamily/clade` |
| `k2p` | how far its two LTRs have diverged. They were identical at insertion, so higher means older. |
| `k2p_time` | that divergence in years, from `--mutation-rate` |
| `confidence` | `high` if it ends in TG...CA and has an exact TSD, `medium` with one of the two, `low` with neither |
| `evidence` | why it was called: its own protein domains, a TSD, similarity to another element, or only a weak protein match |
| `family` | its family name |
| `nest_status` | which elements sit inside it (`nest-outer`) or around it (`nest-inner`) |

For a set with few false calls, keep `confidence` = `high`. This also drops many real elements, mostly old ones that
have lost these marks.

Working files are deleted at the end. Add `--keep-intermediates` if you plan to add genomes or redraw the plots later.
Every file and column: [docs/outputs.md](docs/outputs.md).

## How good is it

LTR_peel is built to miss as little as possible. In simulated genomes, where every element is known, it was the most
accurate of nine tools overall (highest F1). HiTE made slightly fewer false calls but missed more.

![ltr_peel and eight other callers on simulated and real genomes](docs/images/benchmark_summary.png)

One nested locus as each tool calls it (A), accuracy by type of element in simulated genomes (B), the share of elements
with protein domains found as they age (C), and how well each tool's elements work as a library for masking real
genomes (D). Precision is the share of calls that are right, recall the share of true elements found, and F1 combines
the two.
[How to read it](benchmarks/README.md#reading-the-summary-figure).

- **Nested elements.** It found 94% of the elements that a later insertion had split in two. The next best tool found
  79%.
- **Old elements.** When the two LTRs were about 85% identical, it still found 90% of elements. No other tool found more
  than 57%.
- **Real genomes.** It finds nearly all the LTR-RT sequence in curated libraries, and also calls much that they lack.
  Some of that is real and some is false.
- **Animals.** Results vary widely. With `--preset animal` it found 89% of reference elements in stickleback, 67% in
  zebra finch, 39% in human and 5% in dog, where most are very old
  ([details](benchmarks/vertebrate_panel/README.md#results-of---preset-animal)).

**When to use another tool:**

- **To build a repeat library** for masking a genome, use HiTE, LTR_retriever (as in EDTA) or DANTE_LTR. Their libraries
  are cleaner.
- **For the very oldest elements with protein domains**, use DANTE_LTR.
- **For exact element ends**, use LTR_retriever or LTR_Finder.
- **For speed**, use Look4LTRs. **For low memory**, use LTR_Finder.

LTR_peel's author ran these tests. LTR_peel was tuned on rice and on simulations from PrinTE, which shares an author
with it. Every command, dataset and limit: [benchmarks/comparison/README.md](benchmarks/comparison/README.md).

## How long

With 16 threads, without plots (which add up to a fifth):

| Genome | Size | Time | Peak memory |
|---|---|---|---|
| *A. thaliana* | 119.7 Mb | 25 min | 8.7 GB |
| rice | 374.5 Mb | 22 min | 8.7 GB |
| zebra finch | 1.14 Gb | 2.6 h | 22.5 GB |
| maize | 2.18 Gb | 6.8 h | 92.6 GB |
| gorilla | 3.55 Gb | 33.4 h | 38.5 GB |

Treat the times as rough, because the server was shared. [All runs](benchmarks/comparison/README.md#resources).

## More

- Many genomes, or a cluster, with Nextflow: [docs/nextflow.md](docs/nextflow.md)
- All benchmarks and how to rerun them: [benchmarks/](benchmarks/README.md)
- Changing the code: [docs/developers.md](docs/developers.md)
- What changed: [CHANGELOG.md](CHANGELOG.md)

## Citing

LTR_peel was extracted from [synLTR](https://github.com/cwb14/synLTR) and shares
its false-positive family caller with
[Kmer2LTR](https://github.com/cwb14/Kmer2LTR). If you use it, please cite this
repository.

The FastLTR caller is adapted from Gene Myers' FastLTR in
[FASTAN](https://github.com/thegenemyers/FASTAN), under FASTAN's license
([`src/ltr_peel/fastltr/LICENSE.FASTAN`](src/ltr_peel/fastltr/LICENSE.FASTAN)),
and takes two fixes from [HiRepEat](https://github.com/AnantMaheshwari/HiRepEat).
If your results rely on it, please also cite HiRepEat: Maheshwari A, Myers EW,
et al. Efficient and precise discovery of LTR-retrotransposon families using
HiRepEat. *bioRxiv* (2026),
[doi:10.64898/2026.10.14.759201](https://doi.org/10.64898/2026.10.14.759201).

## License

[GPL-3.0-or-later](LICENSE).
