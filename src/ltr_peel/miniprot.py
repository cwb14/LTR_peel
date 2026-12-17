"""Align proteins to a genome with miniprot, in batches when the genome is very large.

miniprot's index takes about 26 GB of memory per Gb of genome. A genome above the
batch size is therefore split into batches of whole sequences, aligned one batch at a
time with the same options. Of each protein's alignments over all batches, those that
miniprot would report on the whole genome are kept: the best-scoring one and any
others scoring at least `--outs` times the best, at most `--outn` in all. On a genome
small enough to do both ways, 99% of the masked bases were the same.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from typing import Callable, Dict, Iterable, List, Tuple

_ID = re.compile(r"(?:^|;)ID=([^;]+)")
_PARENT = re.compile(r"(?:^|;)Parent=([^;]+)")
_TARGET = re.compile(r"(?:^|;)Target=(\S+)")
_RANK = re.compile(r"(^|;)Rank=\d+")

Alignment = Tuple[float, str, List[str]]        # score, ID, its GFF3 lines


def plan_batches(lengths: Iterable[Tuple[str, int]], limit: float) -> List[List[str]]:
    """Consecutive sequence names in batches of at most `limit` bp; a longer single
    sequence gets a batch of its own."""
    batches: List[List[str]] = []
    size = 0
    for name, length in lengths:
        if not batches or size + length > limit:
            batches.append([])
            size = 0
        batches[-1].append(name)
        size += length
    return batches


def read_alignments(gff: str, keep: Dict[str, List[Alignment]]) -> None:
    """Add each alignment of a miniprot GFF3 to keep[protein]."""
    by_id: Dict[str, Tuple[float, str, List[str]]] = {}
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] == "mRNA":
                by_id[_ID.search(f[8]).group(1)] = (
                    float(f[5]), _TARGET.search(f[8]).group(1), [line])
            else:
                by_id[_PARENT.search(f[8]).group(1)][2].append(line)
    for aid, (score, protein, lines) in by_id.items():
        keep[protein].append((score, aid, lines))


def write_best(keep: Dict[str, List[Alignment]], out, prefix: str, outn: int, outs: float) -> int:
    """Write the alignments miniprot would keep, with fresh IDs and ranks."""
    out.write("##gff-version 3\n")
    n = 0
    for alignments in keep.values():
        alignments.sort(key=lambda a: -a[0])
        floor = outs * alignments[0][0]
        for rank, (_, aid, lines) in enumerate(
                [a for a in alignments if a[0] >= floor][:outn], 1):
            n += 1
            own = re.compile(rf"(^|;)(ID|Parent)={re.escape(aid)}(?=;|$)")
            for line in lines:
                f = line.rstrip("\n").split("\t")
                attrs = own.sub(rf"\g<1>\g<2>={prefix}{n:06d}", f[8])
                f[8] = _RANK.sub(rf"\g<1>Rank={rank}", attrs)
                out.write("\t".join(f) + "\n")
    return n


def _align(miniprot: str, options: List[str], genome: str, proteins: str, gff: str) -> None:
    cmd = [miniprot, *options, genome, proteins]
    with open(gff, "w") as out:
        r = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"miniprot failed (exit {r.returncode}; below 0 means it was killed, "
                           f"usually for memory):\n{(r.stderr or '').strip()[-2000:]}")


def run(miniprot: str, genome: str, proteins: str, out_gff: str, *, prefix: str, threads: int,
        outn: int, outs: float, outc: float, batch_gb: float,
        iter_fasta: Callable, write_fasta: Callable, verbose: bool = False) -> None:
    """Write miniprot's GFF3 to `out_gff`, which appears only once complete."""
    options = ["--gff-only", "-t", str(threads), "-P", prefix,
               "--outn", str(outn), "--outs", str(outs), "--outc", str(outc)]
    if verbose:
        print(f"  $ {miniprot} {' '.join(options)} {genome} {proteins}", file=sys.stderr)
    part = out_gff + ".part"
    limit = batch_gb * 1e9
    # Letters only ever take less room than the file, so a small plain file needs no count.
    lengths: List[Tuple[str, int]] = []
    if limit > 0 and (str(genome).endswith(".gz") or os.path.getsize(genome) > limit):
        lengths = [(name, len(seq)) for name, seq in iter_fasta(genome)]
    if sum(n for _, n in lengths) <= limit or limit <= 0:
        _align(miniprot, options, genome, proteins, part)
        os.replace(part, out_gff)
        return

    batches = plan_batches(lengths, limit)
    print(f"[Step2] genome above {batch_gb:g} Gb: aligning proteins in {len(batches)} batches "
          f"of sequences")
    keep: Dict[str, List[Alignment]] = defaultdict(list)
    with tempfile.TemporaryDirectory(prefix="miniprot.", dir=os.path.dirname(
            os.path.abspath(out_gff))) as tmp:
        records = iter_fasta(genome)
        for i, names in enumerate(batches, 1):
            fa, gff = os.path.join(tmp, "batch.fa"), os.path.join(tmp, "batch.gff")
            write_fasta((rec for _, rec in zip(names, records)), fa)
            _align(miniprot, options, fa, proteins, gff)
            read_alignments(gff, keep)
            if verbose:
                print(f"  batch {i}/{len(batches)} done", file=sys.stderr)
    with open(part, "w") as out:
        write_best(keep, out, prefix, outn, outs)
    os.replace(part, out_gff)
