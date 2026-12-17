"""Keep more than one LTRharvest pair per chain of overlapping pairs.

`gt ltrharvest -overlaps best`, its default, reports one pair, the most similar, out of
every chain of pairs that overlap. In repeat-dense sequence a chain spans tens of kb, so
real elements lose to a SINE or LINE pair beside them. Run with `-overlaps all` instead,
LTRharvest reports every pair, and `thin` keeps

* the pair `-overlaps best` would have reported, and
* one pair per two LTR loci, when neither locus pairs with more than a few others. The
  LTRs of one element are a local two-copy repeat, while SINE, LINE and satellite units
  pair with many neighbours.
"""

from __future__ import annotations

from collections import defaultdict
from typing import Dict, Iterable, List, NamedTuple, Set, Tuple

SAME_LOCUS = 0.5            # reciprocal overlap at which two LTR intervals are one locus

Locus = Tuple[str, int, int]


class Pair(NamedTuple):
    line: int
    start: int
    end: int
    left: Locus
    right: Locus
    similarity: float


def _parse(lines: List[str]) -> List[Pair]:
    pairs = []
    for i, line in enumerate(lines):
        f = line.split()
        if line.startswith("#") or len(f) < 11:
            continue
        try:
            pairs.append(Pair(i, int(f[0]), int(f[1]), (f[10], int(f[3]), int(f[4])),
                              (f[10], int(f[6]), int(f[7])), float(f[9])))
        except ValueError:
            continue
    return pairs


def chain_best(pairs: List[Pair]) -> Set[int]:
    """Lines `-overlaps best` would keep: the most similar pair of each chain."""
    keep: Set[int] = set()
    chain: List[Pair] = []
    seq, end = None, -1
    for p in sorted(pairs, key=lambda p: (p.left[0], p.start, p.end)):
        if chain and (p.left[0] != seq or p.start > end):
            keep.add(max(chain, key=lambda x: x.similarity).line)
            chain, end = [], -1
        chain.append(p)
        seq, end = p.left[0], max(end, p.end)
    if chain:
        keep.add(max(chain, key=lambda x: x.similarity).line)
    return keep


def loci(intervals: Iterable[Locus]) -> Dict[Locus, int]:
    """{LTR interval: number of its locus}, grouping intervals by reciprocal overlap with
    the first member of a locus."""
    label: Dict[Locus, int] = {}
    active: List[Tuple[str, int, int, int]] = []
    n = 0
    for iv in sorted(set(intervals)):
        seq, s, e = iv
        active = [c for c in active if c[0] == seq and c[2] >= s]
        for _, cs, ce, number in active:
            shared = min(e, ce) - max(s, cs) + 1
            if shared >= SAME_LOCUS * max(e - s + 1, ce - cs + 1):
                label[iv] = number
                break
        else:
            label[iv] = n
            active.append((seq, s, e, n))
            n += 1
    return label


def thin(scn: str, max_partners: int) -> Tuple[str, dict]:
    """(the table with the pairs to keep, counts). Comment lines stay as they are."""
    lines = scn.splitlines(keepends=True)
    pairs = _parse(lines)
    if not pairs:
        return scn, {}
    best = chain_best(pairs)
    label = loci(iv for p in pairs for iv in (p.left, p.right))
    partners: Dict[int, Set[int]] = defaultdict(set)
    for p in pairs:
        a, b = label[p.left], label[p.right]
        partners[a].add(b)
        partners[b].add(a)

    have = {(label[p.left], label[p.right]) for p in pairs if p.line in best}
    pick: Dict[Tuple[int, int], Tuple[tuple, int]] = {}
    for p in pairs:
        key = (label[p.left], label[p.right])
        if key in have or max(len(partners[k]) for k in key) > max_partners:
            continue
        rank = (p.left[2] - p.left[1] + p.right[2] - p.right[1], p.similarity)  # longest LTRs
        if key not in pick or rank > pick[key][0]:
            pick[key] = (rank, p.line)
    extra = {line for _, line in pick.values()}
    drop = {p.line for p in pairs} - best - extra
    return ("".join(x for i, x in enumerate(lines) if i not in drop),
            {"pairs_all": len(pairs), "pairs_best": len(best), "pairs_added": len(extra)})
