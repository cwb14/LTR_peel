"""TEsorter2's second pass, run on the targets LTR_peel chooses.

The second pass gives a candidate the class of a similar sequence. TEsorter2 2.0.0 compares
with every sequence it classified, whatever the class, and does nothing when protein hits
classified none, even with a library of known elements at hand. Both lose LTR-RTs:

- Candidates overlap. In a mammal thousands of them are pairs of LINE fragments, and the long
  but failing alignments to those fill minimap2's list of hits before a true relative is
  reached (human chromosome subset: 18% fewer rule-passing candidates).
- A late round often holds only old copies without protein domains, which the elements of the
  earlier rounds would identify.

The search, its thresholds and its files are TEsorter2's own `blast_pass2`.
"""
from __future__ import annotations

import os
import sqlite3
from pathlib import Path
from typing import Callable, Collection, Dict, Iterator, Optional, Tuple

Class = Tuple[str, str, str]                 # order, superfamily, clade


def read_classes(cls_tsv) -> Dict[str, Class]:
    """{candidate: (order, superfamily, clade)} from a TEsorter table."""
    out = {}
    with open(cls_tsv) as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 4 and not line.startswith("#"):
                out[cols[0]] = (cols[1], cols[2], cols[3])
    return out


def _records(path) -> Iterator[Tuple[str, list]]:
    name, lines = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, lines
                name, lines = line[1:].split()[0], []
            elif name is not None:
                lines.append(line)
    if name is not None:
        yield name, lines


def write_input(candidates_fa, library_fa: Optional[str], classes: Dict[str, Class],
                out_fa, not_targets: Collection[str] = ()) -> Dict[str, Class]:
    """Write every sequence the search needs to `out_fa` and return the targets among them.

    Targets are the candidates classified as LTR and the library, named `id#Order/Superfamily/
    Clade`; a library element that is a candidate too keeps the class its own protein hits gave
    it. Candidates of another order are left out, as neither targets nor queries. Those in
    `not_targets` are queries even when the library has them.
    """
    targets = {n: c for n, c in classes.items() if c[0] == "LTR"}
    other = classes.keys() - targets.keys()
    with open(out_fa, "w") as out:
        extra = {}
        for name, _ in (_records(library_fa) if library_fa else ()):
            seq_id, _, label = name.partition("#")
            parts = label.split("/")
            if len(parts) < 2 or seq_id in other or seq_id in extra or seq_id in not_targets:
                continue
            extra[seq_id] = (parts[0], parts[1] or "unknown",
                             parts[2] if len(parts) > 2 and parts[2] else "unknown")
        seen = set()
        for path in filter(None, (candidates_fa, library_fa)):
            for name, lines in _records(path):
                seq_id = name.partition("#")[0]
                if seq_id in other or seq_id in seen or (path == library_fa
                                                         and seq_id not in extra):
                    continue
                seen.add(seq_id)
                out.write(f">{seq_id}\n")
                out.writelines(lines)
    return {**extra, **targets}


def run(candidates_fa, library_fa: Optional[str], cls_tsv, outdir, blast_pass2: Callable,
        rule: str, threads: int, aligner: str = "minimap2", minimap2_extra: str = "",
        not_targets: Collection[str] = ()) -> int:
    """Search, append the candidates that inherited a class to `cls_tsv`, return their number.

    `blast_pass2` is TEsorter2's function; its alignments end up in `outdir`/blast_pass2.
    """
    os.makedirs(outdir, exist_ok=True)
    fasta = Path(outdir) / "second_pass.fa"
    targets = write_input(candidates_fa, library_fa, read_classes(cls_tsv), fasta, not_targets)
    if not targets:
        fasta.unlink()
        return 0
    identity, coverage, length = (float(x) for x in rule.split("-"))
    conn = sqlite3.connect(":memory:")       # only takes TEsorter2's own copy of the hits
    try:
        found = blast_pass2(
            str(fasta), conn,
            hmm_classifications={n: {"id": n, "order": o, "superfamily": s, "clade": c}
                                 for n, (o, s, c) in targets.items()},
            n_processors=threads, min_identity=identity, min_coverage=coverage,
            min_length=length, outdir=str(outdir), aligner=aligner,
            minimap2_extra=minimap2_extra)
    finally:
        conn.close()
        fasta.unlink()
    with open(cls_tsv, "a") as out:
        for r in found:
            out.write("\t".join((r["id"], r["order"], r["superfamily"], r["clade"],
                                 "none", "?", "none")) + "\n")
    return len(found)
