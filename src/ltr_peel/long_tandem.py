"""Mask tandem arrays with long repeat units (satellites) before the LTR callers run.

The standard TRF mask covers microsatellites alone (units up to 10 bp, 40 copies). Two
neighbouring units of a long-unit satellite look like an LTR pair, so satellite-rich
genomes give thousands of false candidates and callers that run into their time limit.
A second TRF-mod call finds arrays with units up to 2 kb.

TRF-mod reports rows that run straight across an element inserted into an array. Only
the parts of a row that do repeat at its period are masked (`periodic_segments`).
"""

from __future__ import annotations

import subprocess
from typing import List, Tuple

import numpy as np

MAX_PERIOD = 2000           # TRF-mod's own limit
MIN_COPIES = 5
MIN_SPAN = 1000             # bp
TRF_ARGS = ["-a", "2", "-b", "7", "-g", "7", "-s", "50"]
WINDOW = 50                 # bp
MIN_IDENTITY = 0.6          # a window repeats when this share of it matches one period away
MIN_GAP = 500               # a stretch this long that does not repeat stays unmasked
MIN_PIECE = 100
EDGE_TRIM = 20              # left unmasked at both ends of a piece: TRF often runs a base or
                            # two past an array, into the ends of an element that abuts it


def _runs(flags) -> List[Tuple[bool, int, int]]:
    """(value, start, end) of every run of equal values."""
    edges = np.flatnonzero(np.diff(flags.astype(np.int8))) + 1
    bounds = [0, *edges.tolist(), len(flags)]
    return [(bool(flags[a]), a, b) for a, b in zip(bounds, bounds[1:]) if b > a]


def periodic_segments(seq, start: int, end: int, period: int) -> List[Tuple[int, int]]:
    """The parts of [start, end) whose bases match those one period away.

    `seq` is the upper-case sequence as a uint8 array. A window's identity is the best
    over a few lags around the period, looking left and right.
    """
    n = end - start
    if period < 1 or n < 2 * period + 2 * WINDOW:
        return [(start, end)]
    part = seq[start:end]
    n_win = n // WINDOW
    best = np.zeros(n_win, dtype=np.float32)
    slack = min(8, max(1, period // 100))
    for lag in range(max(1, period - slack), min(n, period + slack + 1)):
        same = part[lag:] == part[:-lag]
        for shift in (0, lag):               # base i against i+lag, then against i-lag
            match = np.zeros(n_win * WINDOW, dtype=np.float32)
            a, b = shift, min(n_win * WINDOW, shift + same.size)
            if b > a:
                match[a:b] = same[:b - a]
            best = np.maximum(best, match.reshape(n_win, WINDOW).mean(axis=1))
    repeats = best >= MIN_IDENTITY
    for value, a, b in _runs(repeats):       # a short island does not split a gap
        if value and (b - a) * WINDOW < 150 and a > 0 and b < n_win:
            repeats[a:b] = False
    # A window across the edge of an inserted element can pass as repeating, so the mask
    # stops one window short of every gap and the element keeps its ends.
    out, cur = [], start
    for value, a, b in _runs(repeats):
        if not value and (b - a) * WINDOW >= MIN_GAP:
            stop = start + (a - 1) * WINDOW
            if stop - cur >= MIN_PIECE:
                out.append((cur, stop))
            cur = min(end, start + (b + 1) * WINDOW)
    if end - cur >= MIN_PIECE:
        out.append((cur, end))
    return out


def _sequence(fasta: str):
    """The one sequence of a chunk FASTA, upper case, as a uint8 array."""
    with open(fasta, "rb") as fh:
        data = b"".join(line.strip() for line in fh if not line.startswith(b">"))
    return np.frombuffer(data.upper(), dtype=np.uint8)


def parse_rows(text: str) -> List[Tuple[str, int, int, int]]:
    """(sequence, start0, end, period) of the arrays long enough to mask."""
    rows = []
    for line in text.splitlines():
        cols = line.split("\t")              # ctg start end period copies ...; 1-based
        try:
            s, e, period, copies = int(cols[1]), int(cols[2]), int(cols[3]), float(cols[4])
        except (IndexError, ValueError):
            continue
        s, e = min(s, e), max(s, e)
        if copies >= MIN_COPIES and e - s + 1 >= MIN_SPAN:
            rows.append((cols[0], s - 1, e, period))
    return rows


def add_arrays(trfmod: str, chunk_fa: str, bed: str, timeout_s: int, stats: dict) -> None:
    """Append a chunk's long-unit arrays to its TRF mask, a BED file.

    A chunk whose search fails or runs past `timeout_s` (0 = no limit) keeps the standard
    mask. `stats` gets "long_rows" and "long_bp" (masked), or "long_skipped".
    """
    try:
        r = subprocess.run([trfmod, *TRF_ARGS, "-p", str(MAX_PERIOD), chunk_fa],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                           timeout=timeout_s or None)
    except subprocess.TimeoutExpired:
        stats["long_skipped"] = 1
        return
    if r.returncode != 0:
        stats["long_skipped"] = 1
        return
    rows = parse_rows(r.stdout)
    if not rows:
        return
    seq = _sequence(chunk_fa)
    masked = np.zeros(seq.size, dtype=bool)
    with open(bed, "a") as fh:
        for name, s, e, period in rows:
            for a, b in periodic_segments(seq, s, min(e, seq.size), period):
                if b - a >= MIN_PIECE + 2 * EDGE_TRIM:
                    a, b = a + EDGE_TRIM, b - EDGE_TRIM
                    fh.write(f"{name}\t{a}\t{b}\tlong_period={period}\n")
                    masked[a:b] = True
                    stats["long_rows"] = stats.get("long_rows", 0) + 1
    stats["long_bp"] = int(masked.sum())
