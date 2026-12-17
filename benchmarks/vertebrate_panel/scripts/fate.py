#!/usr/bin/env python3
"""fate.py: say at which LTR_peel step each reference LTR element was lost.

Reads the tables one LTR_peel run kept (run with --keep-intermediates), either from
RUN_DIR/intermediates.tar.gz (read in place, never unpacked) or as loose files in
RUN_DIR, and matches every reference element against the candidates present at each
pipeline stage.

Stages (the file that decides each; <W> = <prefix>_r<N>.work/<prefix>_r<N>):
  0 no_candidate   nothing matched at any stage
  1 raw            <W>.{ltrharvest,ltrfinder,fastltr}.stitched.scn
  2 length_filter  <W>.ltrtools.stitched.filtered.scn
  3 sdust          <W>.ltrtools.stitched.sdust.scn (dust_frac from <W>.sdust.tsv)
  4 bounded        headers of <W>.bounded.fa.gz (Kmer2LTR-trimmed, Step8a passed)
  5 classified     <W>.kmer2ltr.tsv (= rows of <W>.bounded.fa.cls.tsv with Order LTR).
                   evidence says what admitted it: hmm (TEsorter2 HMM classification,
                   <W>.bounded.fa.<db>.cls.tsv), tsd (a TSD at the Kmer2LTR ends seeds
                   pass 2), pass2 (homology to a classified element, pass2.tsv) or
                   weak_hmm (none of these: LTR_peel adds an LTR/unknown/unknown row
                   for any element with a raw HMM hit of any kind; inferred)
  6 round_output   <prefix>_r<N>_ltr.tsv (after overlap resolution, Step 9b)
  7 pooled         <prefix>_depth<N>_ltr.tsv (all rounds reconciled, before the FP check)
  8 fp_check       pooled element not in a flagged family (<run>_fpcheck.fp_families.tsv
                   + <run>_all_ltr.consensus_id*_cluster.tsv) and not tandem-flagged
                   (<run>_fpcheck.tandem.tsv)
  9 final          <prefix>_all_depth_LTR_cleaned.gff3

A candidate matches a reference when their reciprocal overlap is >= --min-ro (0.8).
last_stage is the highest stage holding a matching candidate, in any round. Stages
1-3 use the callers' coordinates and stages 4-9 Kmer2LTR's trimmed ones, so each
stage is matched by overlap on its own coordinates. A looser level is reported
beside it: cover_last_stage counts candidates that cover >= --min-cover (0.5) of the
reference, and ltr_last_stage those whose two LTRs each overlap the reference's
(needs --ref-ltr-cols).

All coordinates read and written are genome based, 1-based, inclusive.
"""
from __future__ import annotations

import argparse
import gzip
import io
import os
import re
import sys
import tarfile
from collections import Counter, defaultdict

import numpy as np

STAGE_NAMES = {0: "no_candidate", 1: "raw", 2: "length_filter", 3: "sdust", 4: "bounded",
               5: "classified", 6: "round_output", 7: "pooled", 8: "fp_check", 9: "final"}
SNAP_BP = 2          # Step 8e may move a bounded end by up to 2 bp
TERMINAL_BP = 100    # stands in for an LTR when no Kmer2LTR row was kept (LTRs are >= 100 bp)
NA = "NA"


def log(msg):
    print(msg, file=sys.stderr)


# ----------------------------------------------------------------------------
# small parsers
# ----------------------------------------------------------------------------
_LOCUS = re.compile(r"^(.+):(\d+)-(\d+)$")


def parse_locus(text):
    """'[genome:]chrom:start-end[#Order/Superfamily/Clade]' -> ((chrom, start, end), label).

    Returns None when the text is not a locus. A leading 'genome:' is dropped."""
    body, _, label = text.strip().partition("#")
    m = _LOCUS.match(body)
    if not m:
        return None
    chrom = m.group(1).rsplit(":", 1)[-1]
    s, e = int(m.group(2)), int(m.group(3))
    if e < s:
        s, e = e, s
    return (chrom, s, e), label


def key_str(key):
    return f"{key[0]}:{key[1]}-{key[2]}" if key else NA


def read_table(fh):
    """Yield one dict per row of a tab-separated table whose first line is the header
    (with or without a leading '#')."""
    header = None
    for line in fh:
        line = line.rstrip("\n")
        if not line.strip():
            continue
        if header is None:
            header = line.lstrip("#").split("\t")
            continue
        if line.startswith("#"):
            continue
        parts = line.split("\t")
        yield {h: (parts[i] if i < len(parts) else "") for i, h in enumerate(header)}


def parse_scn(fh):
    """Stitched SCN rows -> (key, (l5s, l5e, l3s, l3e), similarity).

    Columns: s(ret) e(ret) l(ret) s(lLTR) e(lLTR) l(lLTR) s(rLTR) e(rLTR) l(rLTR) sim
    seq-nr [chunk] chrom. Whitespace separated, chromosome last, genome coordinates."""
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.split()
        if len(p) < 12:
            continue
        try:
            n = [int(p[i]) for i in (0, 1, 3, 4, 6, 7)]
            sim = float(p[9])
        except ValueError:
            continue
        s, e = min(n[0], n[1]), max(n[0], n[1])
        yield (p[-1], s, e), (n[2], n[3], n[4], n[5]), sim


def fasta_header_keys(fh):
    keys = set()
    for line in fh:
        if line.startswith(">"):
            got = parse_locus(line[1:].split()[0])
            if got:
                keys.add(got[0])
    return keys


def to_int(text, default=None):
    try:
        return int(text)
    except (TypeError, ValueError):
        return default


_ELEMENT_FIELDS = ("seq_len", "ltr5_start", "ltr5_end", "ltr3_start", "ltr3_end", "ltr5_len",
                   "ltr3_len", "identity", "k2p", "bitscore", "motif", "tsd", "tsd_offset",
                   "strand", "family", "confidence", "domains", "nest_status")


def parse_element_table(fh):
    """Kmer2LTR-style element table (kmer2ltr.tsv, _r<N>_ltr.tsv, _depth<N>_ltr.tsv).

    seq_id is 'chrom:start-end#label' in genome coordinates. The LTR columns are
    relative to the element, 1-based, and are returned as genome coordinates."""
    out = {}
    for row in read_table(fh):
        got = parse_locus(row.get("seq_id", ""))
        if not got:
            continue
        key, label = got
        rec = {f: row.get(f, NA) for f in _ELEMENT_FIELDS}
        rec["label"] = label
        rel = [to_int(row.get(c)) for c in ("ltr5_start", "ltr5_end", "ltr3_start", "ltr3_end")]
        rec["ltr"] = None if None in rel else tuple(key[1] + v - 1 for v in rel)
        out[key] = rec
    return out


# ----------------------------------------------------------------------------
# interval index
# ----------------------------------------------------------------------------
class IntervalIndex:
    """Intervals (1-based inclusive) with a payload each; overlap queries by chromosome."""

    def __init__(self):
        self._raw = defaultdict(list)
        self._idx = {}
        self.items = []

    def add(self, key, item):
        self._raw[key[0]].append((key[1], key[2], len(self.items)))
        self.items.append(item)

    def build(self):
        for chrom, rows in self._raw.items():
            arr = np.array(sorted(rows), dtype=np.int64).reshape(-1, 3)
            self._idx[chrom] = (arr[:, 0], arr[:, 1], np.maximum.accumulate(arr[:, 1]), arr[:, 2])
        self._raw.clear()
        return self

    def __len__(self):
        return len(self.items)

    def chroms(self):
        return set(self._idx)

    def overlapping(self, chrom, s, e):
        """[(item, start, end)] of the intervals sharing at least 1 bp with chrom:s-e."""
        got = self._idx.get(chrom)
        if got is None:
            return []
        starts, ends, run_max, ids = got
        hi = int(np.searchsorted(starts, e, side="right"))      # starts <= e
        lo = int(np.searchsorted(run_max[:hi], s, side="left"))  # first with an end >= s before it
        if lo >= hi:
            return []
        sel = np.nonzero(ends[lo:hi] >= s)[0] + lo
        return [(self.items[int(ids[i])], int(starts[i]), int(ends[i])) for i in sel]


def overlap_stats(s1, e1, s2, e2):
    """(overlap bp, reciprocal overlap, fraction of interval 2 covered)."""
    ovl = min(e1, e2) - max(s1, s2) + 1
    if ovl <= 0:
        return 0, 0.0, 0.0
    return ovl, ovl / max(e1 - s1 + 1, e2 - s2 + 1), ovl / (e2 - s2 + 1)


def spans_overlap(a, b):
    return a is not None and b is not None and min(a[1], b[1]) >= max(a[0], b[0])


def ltrs_overlap(cand_ltr, ref_ltr):
    """Both LTRs of the candidate overlap the reference's, left with left, right with right."""
    return (spans_overlap(cand_ltr[0:2], ref_ltr[0:2])
            and spans_overlap(cand_ltr[2:4], ref_ltr[2:4]))


def terminal_ltr(key):
    """Outer TERMINAL_BP at each end, for a bounded element whose LTR pair was not kept."""
    _, s, e = key
    return (s, min(e, s + TERMINAL_BP - 1), max(s, e - TERMINAL_BP + 1), e)


# ----------------------------------------------------------------------------
# reading a run
# ----------------------------------------------------------------------------
class Round:
    def __init__(self, n):
        self.n = n
        self.raw = {}            # key -> {"callers": set, "ltr": 4-tuple, "sim": float}
        self.filtered = None     # keys in ltrtools.stitched.filtered.scn
        self.sdust = None        # keys in ltrtools.stitched.sdust.scn
        self.intact = None       # keys in ltrtools.intact_for_tesorter.fa (Step 7)
        self.dust = {}           # key -> (dust_frac, verdict)
        self.bounded = None      # keys in bounded.fa
        self.k2l = {}            # classified elements, key -> element record
        self.cls = {}            # key -> cls.tsv row (pass 1 + pass 2)
        self.hmm_cls = {}        # key -> Order in <db>.cls.tsv (pass 1, HMM)
        self.dom = defaultdict(list)   # key -> [(class path, gene)] HMM hits
        self.pass2 = {}          # key -> (status, pid, qcov, tcov, target)
        self.conflicts = {}      # dropped key -> row
        self.withdrawn = {}      # key -> inners text
        self.out = {}            # round output, key -> element record
        self.masks = {"genic": [], "trf_long": []}
        self.level = {}          # raw key -> 1..3, bounded key -> 4..6
        self.pre = IntervalIndex()
        self.bnd = IntervalIndex()

    def finish(self):
        for key in self.raw:
            lvl = 1
            if self.filtered is None or key in self.filtered:
                lvl = 2
                if self.sdust is None or key in self.sdust:
                    lvl = 3
            self.level[key] = lvl
            self.pre.add(key, key)
        self.pre.build()
        self.no_bounded_fasta = self.bounded is None
        bounded = set(self.bounded or ()) | set(self.k2l) | set(self.out)
        self.bounded = bounded
        for key in bounded:
            self.level[("b",) + key] = 6 if key in self.out else 5 if key in self.k2l else 4
            self.bnd.add(key, key)
        self.bnd.build()

    def bounded_inside(self, key):
        """Bounded elements lying inside a raw candidate (Kmer2LTR only trims; +- snap)."""
        chrom, s, e = key
        return [b for b, bs, be in self.bnd.overlapping(chrom, s, e)
                if bs >= s - SNAP_BP and be <= e + SNAP_BP]

    def parent_of(self, bkey):
        """The raw candidate a bounded element was most likely cut from: the tightest
        candidate that passed sdust and contains it."""
        chrom, s, e = bkey
        best = None
        for c, cs, ce in self.pre.overlapping(chrom, s, e):
            if cs - SNAP_BP <= s and e <= ce + SNAP_BP and self.level[c] == 3:
                if self.intact is not None and c not in self.intact:
                    continue
                if best is None or (ce - cs) < (best[2] - best[1]):
                    best = c
        return best


class Run:
    """Every table of one LTR_peel run that fate tracing needs."""

    def __init__(self, prefix, run_prefix=None):
        self.prefix = prefix
        self.run_prefix = run_prefix or prefix
        self.rounds = {}
        self.depth = {}          # key -> element record (+ "depth")
        self.clean = {}
        self.rejoined = {}       # old key -> new key
        self.reboundary = {}     # old key -> row
        self.member2rep = {}     # key -> rep key
        self.fam_size = Counter()
        self.fp_fams = {}        # rep key -> row of fp_families.tsv
        self.fam_scores = {}     # rep key -> row of family_scores.tsv
        self.tandem = {}         # key -> (up, dn, verdict)
        self.gff = {}            # key -> {"attrs": dict, "ltr": 4-tuple or None, "strand": str}
        self.log_counts = {}     # round -> text from ltr_peel.log
        self.seen = []
        self.have_gff = False
        self.dep_idx = IntervalIndex()
        self.gff_idx = IntervalIndex()
        p, rp = re.escape(self.prefix), re.escape(self.run_prefix)
        w = rf"^{p}_r(\d+)\.work/{p}_r\d+\."
        self._dispatch = [
            (re.compile(w + r"(ltrharvest|ltrfinder|fastltr)\.stitched\.scn$"), self._raw_scn),
            (re.compile(w + r"ltrtools\.stitched\.(filtered|sdust)\.scn$"), self._stage_scn),
            (re.compile(w + r"sdust\.tsv$"), self._sdust_tsv),
            (re.compile(w + r"(ltrtools\.intact_for_tesorter|bounded)\.fa(?:\.gz)?$"), self._fasta),
            (re.compile(w + r"kmer2ltr\.tsv$"), self._k2l),
            (re.compile(w + r"bounded\.fa\.cls\.tsv$"), self._cls),
            (re.compile(w + r"bounded\.fa\.\w+\.cls\.tsv$"), self._hmm_cls),
            (re.compile(w + r"bounded\.fa\.\w+\.dom\.tsv$"), self._dom),
            (re.compile(rf"^{p}_r(\d+)\.work/\w+_pass2/pass2\.tsv$"), self._pass2),
            (re.compile(w + r"conflicts\.tsv$"), self._conflicts),
            (re.compile(w + r"withdrawn_outers\.tsv$"), self._withdrawn),
            (re.compile(w + r"(genic)\.mask\.bed$"), self._bed),
            (re.compile(w + r"(trf_long)\.bed$"), self._bed),
            (re.compile(rf"^{p}_r(\d+)_ltr\.tsv$"), self._round_out),
            (re.compile(rf"^{p}_depth(\d+)_(clean_)?ltr\.tsv$"), self._depth),
            (re.compile(rf"^{p}_rejoined\.tsv$"), self._rejoined),
            (re.compile(rf"^{p}_reboundary\.tsv$"), self._reboundary),
            (re.compile(rf"^{rp}_all_ltr\.consensus_id[0-9.]+_cluster\.tsv$"), self._clusters),
            (re.compile(rf"^{rp}_fpcheck\.(fp_families|family_scores)\.tsv$"), self._fp_table),
            (re.compile(rf"^{rp}_fpcheck\.tandem\.tsv$"), self._tandem),
            (re.compile(rf"^{p}_all_depth_LTR_cleaned\.gff3$"), self._gff3),
            (re.compile(r"^ltr_peel\.log$"), self._log),
        ]

    # ---- loading ----
    def load(self, run_dir, verbose=False):
        tar_path = os.path.join(run_dir, "intermediates.tar.gz")
        done = set()
        if os.path.isfile(tar_path):
            with tarfile.open(tar_path, "r:gz") as tar:      # one pass in file order, nothing unpacked
                for member in tar:
                    name = member.name[2:] if member.name.startswith("./") else member.name
                    if member.isfile() and self._wanted(name):
                        self._feed(name, tar.extractfile(member))
                        done.add(name)
        for root, _dirs, files in os.walk(run_dir):
            for fn in files:
                name = os.path.relpath(os.path.join(root, fn), run_dir)
                if name not in done and self._wanted(name):
                    with open(os.path.join(root, fn), "rb") as fh:
                        self._feed(name, fh)
        if not self.seen:
            sys.exit(f"error: no LTR_peel table with prefix '{self.prefix}' in {run_dir} "
                     f"(looked in intermediates.tar.gz and for loose files)")
        if not self.rounds:
            sys.exit(f"error: no {self.prefix}_r<N>.work tables in {run_dir}; the run must be "
                     f"made with --keep-intermediates")
        self._finish(verbose)
        return self

    def _wanted(self, name):
        return any(rx.match(name) for rx, _ in self._dispatch)

    def _feed(self, name, binary):
        for rx, handler in self._dispatch:
            m = rx.match(name)
            if m:
                raw = gzip.GzipFile(fileobj=binary) if name.endswith(".gz") else binary
                handler(m, io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline=""))
                self.seen.append(name)
                return

    def _round(self, m):
        n = int(m.group(1))
        if n not in self.rounds:
            self.rounds[n] = Round(n)
        return self.rounds[n]

    def _raw_scn(self, m, fh):
        rnd, caller = self._round(m), m.group(2)
        for key, ltr, sim in parse_scn(fh):
            rec = rnd.raw.setdefault(key, {"callers": set(), "ltr": ltr, "sim": sim})
            rec["callers"].add(caller)

    def _stage_scn(self, m, fh):
        setattr(self._round(m), m.group(2), {key for key, _, _ in parse_scn(fh)})

    def _sdust_tsv(self, m, fh):
        rnd = self._round(m)
        for row in read_table(fh):
            got = parse_locus(row.get("name", ""))
            if got:
                rnd.dust[got[0]] = (row.get("dust_frac", NA), row.get("verdict", NA))

    def _fasta(self, m, fh):
        attr = "bounded" if m.group(2) == "bounded" else "intact"
        setattr(self._round(m), attr, fasta_header_keys(fh))

    def _k2l(self, m, fh):
        self._round(m).k2l = parse_element_table(fh)

    def _round_out(self, m, fh):
        self._round(m).out = parse_element_table(fh)

    @staticmethod
    def _cls_rows(fh):
        for row in read_table(fh):
            got = parse_locus(row.get("TE", ""))
            if got:
                yield got[0], row

    def _cls(self, m, fh):
        rnd = self._round(m)
        for key, row in self._cls_rows(fh):
            rnd.cls[key] = row

    def _hmm_cls(self, m, fh):
        rnd = self._round(m)
        for key, row in self._cls_rows(fh):
            rnd.hmm_cls[key] = row.get("Order", "")

    def _dom(self, m, fh):
        rnd = self._round(m)
        for line in fh:                      # id = 'chrom:s-e|Class path:gene'
            if line.startswith("#") or "|" not in line:
                continue
            name, _, hit = line.split("\t", 1)[0].partition("|")
            got = parse_locus(name)
            if got:
                path, _, gene = hit.rpartition(":")
                rnd.dom[got[0]].append((path, gene))

    def _pass2(self, m, fh):
        rnd = self._round(m)
        for line in fh:                      # query, pass|fail, identity, qcov, tcov, target
            p = line.rstrip("\n").split("\t")
            got = parse_locus(p[0]) if len(p) >= 6 else None
            if got:
                rnd.pass2[got[0]] = tuple(p[1:6])

    def _conflicts(self, m, fh):
        rnd = self._round(m)
        for row in read_table(fh):
            got = parse_locus(row.get("dropped", ""))
            if got:
                rnd.conflicts[got[0]] = row

    def _withdrawn(self, m, fh):
        rnd = self._round(m)
        for row in read_table(fh):
            got = parse_locus(row.get("withdrawn", ""))
            if got:
                rnd.withdrawn[got[0]] = row.get("inners", "")

    def _bed(self, m, fh):
        rows = self._round(m).masks[m.group(2)]
        for line in fh:                      # BED: 0-based start, end exclusive
            p = line.split("\t")
            if len(p) >= 3 and p[1].isdigit() and p[2].strip().isdigit():
                rows.append((p[0], int(p[1]) + 1, int(p[2])))

    def _depth(self, m, fh):
        target = self.clean if m.group(2) else self.depth
        for key, rec in parse_element_table(fh).items():
            rec["depth"] = m.group(1)
            target[key] = rec

    def _rejoined(self, m, fh):
        for row in read_table(fh):
            old, new = parse_locus(row.get("old_key", "")), parse_locus(row.get("new_key", ""))
            if old and new:
                self.rejoined[old[0]] = new[0]

    def _reboundary(self, m, fh):
        for row in read_table(fh):
            old = parse_locus(row.get("old_seq_id", ""))
            if not old:
                continue
            new = parse_locus(row.get("new_seq_id", ""))
            self.reboundary[old[0]] = {"new": new[0] if new else None,
                                       "decision": row.get("decision", ""),
                                       "reason": row.get("reason", ""),
                                       "ext": f"{row.get('ext5', NA)},{row.get('ext3', NA)}"}

    def _clusters(self, m, fh):
        for line in fh:                      # representative <tab> member
            p = line.rstrip("\n").split("\t")
            if len(p) < 2:
                continue
            rep, mem = parse_locus(p[0]), parse_locus(p[1])
            if rep and mem:
                self.member2rep[mem[0]] = rep[0]
                self.fam_size[rep[0]] += 1

    def _fp_table(self, m, fh):
        target = self.fp_fams if m.group(1) == "fp_families" else self.fam_scores
        for row in read_table(fh):
            got = parse_locus(row.get("rep", ""))
            if got:
                target[got[0]] = row

    def _tandem(self, m, fh):
        for row in read_table(fh):
            got = parse_locus(row.get("element", ""))
            if got:
                self.tandem[got[0]] = (row.get("up", NA), row.get("dn", NA), row.get("verdict", ""))

    def _gff3(self, m, fh):
        self.have_gff = True
        by_id, ltrs = {}, defaultdict(dict)
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            if p[2] == "LTR_retrotransposon":
                key = (p[0], int(p[3]), int(p[4]))
                self.gff[key] = {"attrs": attrs, "ltr": None, "strand": p[6]}
                by_id[attrs.get("ID", "")] = key
            elif p[2] == "long_terminal_repeat":
                side = "l" if attrs.get("ID", "").endswith(".lLTR") else "r"
                ltrs[attrs.get("Parent", "")][side] = (int(p[3]), int(p[4]))
        for fid, sides in ltrs.items():
            if fid in by_id and "l" in sides and "r" in sides:
                self.gff[by_id[fid]]["ltr"] = sides["l"] + sides["r"]

    def _log(self, m, fh):
        rnd = None
        for line in fh.read().replace("\r", "\n").split("\n"):
            got = re.match(r"^Round (\d+) / ", line)
            if got:
                rnd = int(got.group(1))
            elif rnd is not None and re.match(r"^\[Step8[ade]?\] (Kmer2LTR bounded|length filter|"
                                              r"bounded FASTA|canonical ends)", line):
                self.log_counts.setdefault(rnd, []).append(line.strip())

    # ---- derived ----
    def _finish(self, verbose):
        for rnd in self.rounds.values():
            rnd.finish()
        self.fp_members = {mem for mem, rep in self.member2rep.items() if rep in self.fp_fams}
        self.out_round = {}
        for n in sorted(self.rounds):
            for key in self.rounds[n].out:
                self.out_round.setdefault(key, n)
        self.rejoined_from = {new: old for old, new in self.rejoined.items()}
        self.final_src = {}      # final key -> pooled key
        for key in self.depth:
            self.dep_idx.add(key, key)
            final, _ = self.final_of(key)
            if final and self.fp_flags(key) == "":
                self.final_src.setdefault(final, key)
        self.dep_idx.build()
        for key in self.gff:
            self.gff_idx.add(key, key)
        self.gff_idx.build()
        if verbose:
            log(f"[fate] read {len(self.seen)} tables for prefix {self.prefix}")
            for n in sorted(self.rounds):
                r = self.rounds[n]
                lv = Counter(r.level.values())
                log(f"[fate] round {n}: raw {len(r.raw)}, after length filter {lv[2] + lv[3]}, "
                    f"after sdust {lv[3]}, bounded {len(r.bounded)}, classified {len(r.k2l)}, "
                    f"round output {len(r.out)}")
                for name, got in (("filtered.scn", r.filtered), ("sdust.scn", r.sdust),
                                  ("intact_for_tesorter.fa", r.intact)):
                    if got is None:
                        log(f"[fate] warning: round {n} has no {name}; that step is taken as passed")
                if r.no_bounded_fasta:
                    log(f"[fate] warning: round {n} has no bounded.fa; stage 4 holds only the "
                        f"classified elements")
            n_pass = sum(1 for k in self.depth if self.fp_flags(k) == "")
            log(f"[fate] pooled {len(self.depth)}, passing the FP check {n_pass}, "
                f"final GFF3 {len(self.gff)}")
            lost = [k for k in self.depth if self.fp_flags(k) == "" and self.final_of(k)[0] is None]
            if self.have_gff and lost:
                log(f"[fate] warning: {len(lost)} pooled element(s) pass the FP check but are "
                    f"not in the final GFF3, e.g. {key_str(lost[0])}")

    def chroms(self):
        out = set()
        for rnd in self.rounds.values():
            out |= rnd.pre.chroms() | rnd.bnd.chroms()
        return out | self.dep_idx.chroms() | self.gff_idx.chroms()

    def fp_flags(self, key):
        """'' when a pooled element passes the FP check, else fp_family, tandem_array or both."""
        flags = []
        if key in self.fp_members:
            flags.append("fp_family")
        if self.tandem.get(key, ("", "", ""))[2] == "tandem":
            flags.append("tandem_array")
        return "+".join(flags)

    def final_of(self, key):
        """A pooled element's final key in the GFF3 and how it got there: (key, how)."""
        rb = self.reboundary.get(key)
        if rb and rb["new"] and rb["decision"] != "rejected":
            how = "reboundary_merged" if rb["decision"] == "merged" else "reboundary_moved"
            return (rb["new"] if rb["new"] in self.gff else None), how
        return (key if key in self.gff else None), "as_called"

    def level_of_pooled(self, key):
        return 7 if self.fp_flags(key) else 8

    def round_of_pooled(self, key):
        """Detection round a pooled element came from (NA when it cannot be told)."""
        return self.out_round.get(self.rejoined_from.get(key, key), NA)

    def origin(self, kind, key):
        """(Round, bounded key) behind a bounded, pooled or final candidate, or None."""
        if kind == "final":
            key = self.final_src.get(key)
        if kind in ("final", "pooled") and key is not None:
            key = self.rejoined_from.get(key, key)
        n = self.out_round.get(key) if key is not None else None
        return (self.rounds[n], key) if n is not None else None

    # ---- fates, by element id ----
    def evidence(self, rnd, key):
        """What admitted a classified element at Step 9: hmm, tsd, pass2 (joined by +),
        or weak_hmm when none of them did (see the module help)."""
        ev = []
        if rnd.hmm_cls.get(key) == "LTR":
            ev.append("hmm")
        if rnd.k2l.get(key, {}).get("tsd", ".") not in (".", NA, ""):
            ev.append("tsd")
        if rnd.pass2.get(key, ("",))[0] == "pass" and parse_locus(rnd.pass2[key][4]) != (key, ""):
            ev.append("pass2")
        row = rnd.cls.get(key, {})
        if (not ev and rnd.hmm_cls and row.get("Order") == "LTR"
                and row.get("Complete") == "none" and row.get("Domains") == "none"):
            ev.append("weak_hmm")       # the row _augment_cls_tsv_with_unknowns appends
        return "+".join(ev) or "."

    def class_of(self, rnd, key):
        """Order/Superfamily/Clade of a bounded element, '.' when TEsorter2 gave none."""
        if key in rnd.out:
            return rnd.out[key]["label"]
        if key in rnd.k2l:
            return rnd.k2l[key]["label"]
        row = rnd.cls.get(key)
        return f"{row.get('Order')}/{row.get('Superfamily')}/{row.get('Clade')}" if row else "."

    def bounded_fate(self, rnd, key):
        """(last stage 4-9, fate, detail) of one bounded element, followed by its id."""
        if key not in rnd.k2l and key not in rnd.out:
            row = rnd.cls.get(key)
            if row and row.get("Order") != "LTR":
                return 4, "non_LTR_order", [f"order={self.class_of(rnd, key)}",
                                            f"domains={row.get('Domains', '.') or '.'}"]
            genes = sorted({g for _, g in rnd.dom.get(key, [])})
            det = ["no HMM hit, no TSD, no pass-2 match",
                   f"hmm_hits={len(rnd.dom.get(key, []))}", f"hmm_genes={','.join(genes) or '.'}"]
            if key in rnd.pass2:
                st, pid, qcov, tcov, target = rnd.pass2[key]
                det.append(f"pass2={st}:identity={pid},qcov={qcov},tcov={tcov},target={target}")
            return 4, "unclassified", det
        if key not in rnd.out:
            row = rnd.conflicts.get(key)
            if row:
                win = parse_locus(row.get("kept", ""))
                wkey = win[0] if win else None
                return 5, "overlap_conflict", [
                    f"kind={row.get('kind')}", f"winner={key_str(wkey)}",
                    f"winner_class={self.class_of(rnd, wkey) if wkey else NA}",
                    f"loser={row.get('dropped_hallmarks')}/bits={row.get('dropped_bitscore')}"
                    f"/domains={row.get('dropped_domains')}",
                    f"winner_evidence={row.get('kept_hallmarks')}/bits={row.get('kept_bitscore')}"
                    f"/domains={row.get('kept_domains')}"]
            if key in rnd.withdrawn:
                return 5, "withdrawn_outer", [f"inners={rnd.withdrawn[key]}"]
            return 5, "step9b_unrecorded", []
        return self.pooled_fate(key, rnd)

    def pooled_fate(self, key, rnd=None):
        """(last stage 6-9, fate, detail) of a round-output or pooled element."""
        if key not in self.depth:
            if not self.depth:
                return 6, "no_pooled_tables", []
            if key in self.rejoined:
                new = self.rejoined[key]
                if new not in self.depth:
                    return 6, "rejoined", [f"rebuilt_as={key_str(new)}", "then=not_pooled"]
                stage, fate, det = self.pooled_fate(new)
                return stage, "rejoined", [f"rebuilt_as={key_str(new)}",
                                           f"then={STAGE_NAMES[stage]}:{fate}"] + det
            # reconcile names no loser: a call from another round that overlaps without
            # nesting beat it, or a rebuilt host absorbed it
            over = [k for k, _, _ in self.dep_idx.overlapping(*key)]
            if over:
                best = max(over, key=lambda k: overlap_stats(k[1], k[2], key[1], key[2])[0])
                return 6, "reconcile_overlap", [
                    f"overlaps={key_str(best)}", f"its_class={self.depth[best]['label']}",
                    f"its_round={self.round_of_pooled(best)}"]
            return 6, "reconcile_unrecorded", []
        flags = self.fp_flags(key)
        if flags:
            det = []
            rep = self.member2rep.get(key)
            if "fp_family" in flags:
                row = self.fp_fams.get(rep, {})
                det += [f"family_rep={key_str(rep)}", f"n={row.get('n', NA)}",
                        f"dominance={row.get('dominance', NA)}",
                        f"reconstitution={row.get('reconstitution', NA)}"]
            if "tandem_array" in flags:
                up, dn, _ = self.tandem[key]
                det += [f"tandem_up={up}", f"tandem_dn={dn}"]
            return 7, flags, det
        final, how = self.final_of(key)
        if final is None:
            return 8, ("no_final_gff3" if not self.have_gff else "missing_from_gff3"), []
        if how == "as_called":
            return 9, "final", []
        return 9, "final", [f"{how}={key_str(final)}", f"ext5,ext3={self.reboundary[key]['ext']}"]


# ----------------------------------------------------------------------------
# tracing one reference
# ----------------------------------------------------------------------------
class Tracer:
    def __init__(self, run, min_ro=0.8, min_cover=0.5):
        self.run, self.min_ro, self.min_cover = run, min_ro, min_cover
        self.mask_idx = {}
        first = run.rounds[min(run.rounds)]
        for name, rows in first.masks.items():
            idx = IntervalIndex()
            for chrom, s, e in rows:
                idx.add((chrom, s, e), None)
            self.mask_idx[name] = idx.build()

    def _hits(self, chrom, s, e):
        """Every candidate overlapping the reference: dicts with scope, level, key, stats."""
        run, out = self.run, []
        for n in sorted(run.rounds):
            rnd = run.rounds[n]
            for key, _cs, _ce in rnd.pre.overlapping(chrom, s, e):
                out.append({"round": n, "level": rnd.level[key], "key": key, "kind": "raw",
                            "ltr": rnd.raw[key]["ltr"]})
            for key, _cs, _ce in rnd.bnd.overlapping(chrom, s, e):
                rec = rnd.out.get(key) or rnd.k2l.get(key)
                out.append({"round": n, "level": rnd.level[("b",) + key], "key": key,
                            "kind": "bounded",
                            "ltr": (rec["ltr"] if rec and rec["ltr"] else terminal_ltr(key))})
        for key, _cs, _ce in run.dep_idx.overlapping(chrom, s, e):
            out.append({"round": None, "level": run.level_of_pooled(key),
                        "key": key, "kind": "pooled",
                        "ltr": run.depth[key]["ltr"] or terminal_ltr(key)})
        for key, _cs, _ce in run.gff_idx.overlapping(chrom, s, e):
            out.append({"round": None, "level": 9, "key": key, "kind": "final",
                        "ltr": run.gff[key]["ltr"] or terminal_ltr(key)})
        for h in out:
            h["ovl"], h["ro"], h["cov"] = overlap_stats(h["key"][1], h["key"][2], s, e)
        return out

    def _masked_bp(self, name, chrom, s, e):
        idx = self.mask_idx.get(name)
        if idx is None or not len(idx):
            return NA
        spans = sorted((max(s, cs), min(e, ce)) for _, cs, ce in idx.overlapping(chrom, s, e))
        total, end = 0, s - 1
        for a, b in spans:
            a = max(a, end + 1)
            if b >= a:
                total += b - a + 1
                end = b
        return str(total)

    def _lost_after(self, h, chrom, s, e):
        """(loss_reason, [detail]) for the candidate h, which matched at the last stage."""
        run = self.run
        key, lvl = h["key"], h["level"]
        if h["kind"] == "final":
            return ".", []
        if h["kind"] == "pooled":
            stage, fate, det = run.pooled_fate(key)
            if stage < 9:
                return fate, det
            final, how = run.final_of(key)        # it survives, but moved off the reference
            _, ro, cov = overlap_stats(final[1], final[2], s, e)
            return how, [f"final={key_str(final)}", f"final_ro={ro:.3f}", f"final_cover={cov:.3f}"]
        rnd = run.rounds[h["round"]]
        if h["kind"] == "bounded":
            stage, fate, det = run.bounded_fate(rnd, key)
            if stage > lvl:                       # its later forms no longer match
                return "later_form_differs", [f"then={STAGE_NAMES[stage]}:{fate}"] + det
            return fate, det
        raw = rnd.raw[key]
        l5s, l5e, l3s, l3e = raw["ltr"]
        shape = [f"cand_len={key[2] - key[1] + 1}", f"caller_ltr_lens={l5e - l5s + 1},{l3e - l3s + 1}",
                 f"caller_internal_len={l3s - l5e - 1}", f"caller_similarity={raw['sim']:g}"]
        if lvl == 1:
            return "length_filter", shape
        if lvl == 2:
            frac, verdict = rnd.dust.get(key, (NA, NA))
            return "sdust_low_complexity", [f"dust_frac={frac}", f"verdict={verdict}"]
        if rnd.intact is not None and key not in rnd.intact:
            return "step7_not_extracted", ["round>=2 keeps only candidates holding a masked "
                                           "earlier-round element"] + shape
        inside = rnd.bounded_inside(key)
        if not inside:
            return "kmer2ltr_or_step8a", ["no bounded element inside the candidate; no_pair, "
                                          "weak_pair, Step8a length gates and same-span "
                                          "duplicates are not recorded per candidate"] + shape
        best = max(inside, key=lambda b: overlap_stats(b[1], b[2], s, e)[0])
        _, ro, cov = overlap_stats(best[1], best[2], s, e)
        stage, fate, _ = run.bounded_fate(rnd, best)
        return "bounded_differently", [f"bounded={key_str(best)}", f"bounded_ro={ro:.3f}",
                                       f"bounded_cover={cov:.3f}",
                                       f"bounded_fate={STAGE_NAMES[stage]}:{fate}"]

    _PRIORITY = {"bounded_differently": 2, "kmer2ltr_or_step8a": 1}

    def trace(self, chrom, s, e, ref_ltr=None):
        """All output fields for one reference element, as a dict."""
        run = self.run
        hits = self._hits(chrom, s, e)
        strict = [h for h in hits if h["ro"] >= self.min_ro]
        cover = [h for h in hits if h["cov"] >= self.min_cover]
        out = {"last_stage": 0, "loss_reason": "no_candidate", "loss_detail": [],
               "best_round": NA, "match_id": NA, "match_ro": NA, "match_cover": NA,
               "n_match": 0, "cand_class": ".", "evidence": ".", "has_domain": NA}

        by_round = {n: max([h["level"] for h in strict
                            if h["round"] == n and h["kind"] in ("raw", "bounded")] or [0])
                    for n in sorted(run.rounds)}
        out["stage_by_round"] = ";".join(f"r{n}:{lv}" for n, lv in by_round.items())

        if strict:
            last = max(h["level"] for h in strict)
            at_last = [h for h in strict if h["level"] == last]
            scored = []
            for h in at_last:
                reason, det = self._lost_after(h, chrom, s, e)
                scored.append((self._PRIORITY.get(reason, 0), h["ro"], -(h["round"] or 0),
                               reason, det, h))
            _, _, _, reason, det, best = max(scored, key=lambda t: t[:3])
            out.update(last_stage=last, loss_reason=reason, loss_detail=det,
                       best_round=best["round"] if best["round"] else NA,
                       match_id=key_str(best["key"]), match_ro=f"{best['ro']:.3f}",
                       match_cover=f"{best['cov']:.3f}", n_match=len(at_last))
            src = ((run.rounds[best["round"]], best["key"]) if best["kind"] == "bounded"
                   else run.origin(best["kind"], best["key"]) if best["kind"] != "raw" else None)
            if src:
                rnd, bkey = src
                out.update(best_round=rnd.n, cand_class=run.class_of(rnd, bkey),
                           evidence=run.evidence(rnd, bkey),
                           has_domain=str(int(bool(rnd.dom.get(bkey)))))
        else:
            near = max(cover or hits, key=lambda h: (h["cov"], h["ro"], h["level"]), default=None)
            if near:
                out["loss_detail"] = [f"nearest={key_str(near['key'])}",
                                      f"nearest_stage={STAGE_NAMES[near['level']]}",
                                      f"nearest_ro={near['ro']:.3f}",
                                      f"nearest_cover={near['cov']:.3f}"]

        callers = set()
        raw_strict = [h for h in strict if h["kind"] == "raw"]
        for h in raw_strict or [h for h in cover if h["kind"] == "raw"]:
            callers |= run.rounds[h["round"]].raw[h["key"]]["callers"]
        out["callers"] = ",".join(sorted(callers)) or "."
        out["callers_match"] = "strict" if raw_strict else "cover" if callers else "."

        out["cover_last_stage"] = max([h["level"] for h in cover] or [0])
        if cover:
            top = max((h for h in cover if h["level"] == out["cover_last_stage"]),
                      key=lambda h: (h["cov"], h["ro"]))
            out["cover_id"], out["cover_ro"] = key_str(top["key"]), f"{top['ro']:.3f}"
        else:
            out["cover_id"], out["cover_ro"] = NA, NA
        if ref_ltr:
            out["ltr_last_stage"] = max([h["level"] for h in hits
                                         if ltrs_overlap(h["ltr"], ref_ltr)] or [0])
        else:
            out["ltr_last_stage"] = NA

        finals = [h for h in hits if h["kind"] == "final"]
        f_strict = [h for h in finals if h["ro"] >= self.min_ro]
        f_cover = [h for h in finals if h["cov"] >= self.min_cover]
        fin = max(f_strict or f_cover, key=lambda h: (h["ro"], h["cov"]), default=None)
        out["final_match"] = "strict" if f_strict else "cover" if f_cover else "none"
        for col in ("final_id", "final_class", "final_identity", "final_confidence",
                    "final_family", "final_family_size", "final_d_start", "final_d_end"):
            out[col] = NA
        if fin:
            attrs = run.gff[fin["key"]]["attrs"]
            out.update(final_id=key_str(fin["key"]), final_class=attrs.get("classification", NA),
                       final_identity=attrs.get("identity", NA),
                       final_confidence=attrs.get("confidence", NA),
                       final_family=attrs.get("family", NA),
                       final_family_size=attrs.get("family_size", NA),
                       final_d_start=fin["key"][1] - s, final_d_end=fin["key"][2] - e)
        out["gene_mask_bp"] = self._masked_bp("genic", chrom, s, e)
        out["trf_long_bp"] = self._masked_bp("trf_long", chrom, s, e)
        out["last_stage_name"] = STAGE_NAMES[out["last_stage"]]
        out["cover_last_stage_name"] = STAGE_NAMES[out["cover_last_stage"]]
        out["loss_detail"] = ";".join(out["loss_detail"]) or "."
        return out


TRACE_COLUMNS = ["last_stage", "last_stage_name", "loss_reason", "loss_detail", "best_round",
                 "stage_by_round", "callers", "callers_match", "match_id", "match_ro",
                 "match_cover", "n_match", "cand_class", "evidence", "has_domain",
                 "cover_last_stage", "cover_last_stage_name", "cover_id", "cover_ro",
                 "ltr_last_stage", "final_match", "final_id", "final_class", "final_identity",
                 "final_confidence", "final_family", "final_family_size", "final_d_start",
                 "final_d_end", "gene_mask_bp", "trf_long_bp"]


# ----------------------------------------------------------------------------
# reference table
# ----------------------------------------------------------------------------
def iter_refs(path, cols, ltr_cols, keep, no_header, seqid_map):
    """Yield (row number, seqid, start, end, ltr 4-tuple or None, [kept values], header names)."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        names = None
        for n, line in enumerate(fh, 1):
            line = line.rstrip("\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if names is None:
                if no_header:
                    names = [str(i + 1) for i in range(len(parts))]
                else:
                    names = line.lstrip("#").split("\t")
                missing = [c for c in cols + ltr_cols + keep if c not in names]
                if missing:
                    sys.exit(f"error: {path}: no column(s) {', '.join(missing)}; the file has: "
                             f"{', '.join(names)}")
                ix = [names.index(c) for c in cols]
                lx = [names.index(c) for c in ltr_cols]
                kx = [names.index(c) for c in keep]
                if not no_header:
                    continue
            if line.startswith("#"):
                continue
            try:
                seqid, s, e = parts[ix[0]], int(parts[ix[1]]), int(parts[ix[2]])
            except (IndexError, ValueError):
                log(f"[fate] warning: {path} line {n}: unreadable coordinates, skipped")
                continue
            if e < s:
                s, e = e, s
            try:                          # a row without LTR coordinates is still traced
                ltr = tuple(sorted(int(parts[i]) for i in lx)) if lx else None
            except (IndexError, ValueError):
                ltr = None
            kept = [parts[i] if i < len(parts) else "" for i in kx]
            yield n, seqid_map.get(seqid, seqid), s, e, ltr, kept


def bin_label(value, edges):
    try:
        x = float(value)
    except ValueError:
        return "NA"
    for lo, hi in zip(edges, edges[1:]):
        if lo <= x < hi:
            return f"[{lo:g},{hi:g})"
    return f"<{edges[0]:g}" if x < edges[0] else f">={edges[-1]:g}"


def run_refs(tracer, args):
    cols = args.ref_cols.split(",")
    ltr_cols = args.ref_ltr_cols.split(",") if args.ref_ltr_cols else []
    keep = args.ref_keep.split(",") if args.ref_keep else []
    if len(cols) != 3 or len(ltr_cols) not in (0, 4):
        sys.exit("error: --ref-cols takes 3 names (seqid,start,end) and --ref-ltr-cols 4")
    if args.group_by and args.group_by not in keep:
        keep.append(args.group_by)
    seqid_map = {}
    if args.seqid_map:
        with open(args.seqid_map) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2 and not line.startswith("#"):
                    seqid_map[p[0]] = p[1]
    edges = [float(x) for x in args.group_bins.split(",")] if args.group_bins else None
    known = tracer.run.chroms()
    counts, totals = Counter(), Counter()
    n_ref = n_unknown = 0
    with open(args.out, "w") as out:
        out.write("\t".join(["ref_seqid", "ref_start", "ref_end"] + keep + TRACE_COLUMNS) + "\n")
        for _n, seqid, s, e, ltr, kept in iter_refs(args.refs, cols, ltr_cols, keep,
                                                    args.ref_no_header, seqid_map):
            n_ref += 1
            n_unknown += seqid not in known
            res = tracer.trace(seqid, s, e, ltr)
            out.write("\t".join([seqid, str(s), str(e)] + kept
                                + [str(res[c]) for c in TRACE_COLUMNS]) + "\n")
            group = "all"
            if args.group_by:
                group = kept[keep.index(args.group_by)]
                if edges:
                    group = bin_label(group, edges)
            counts[(group, res["last_stage"], res["loss_reason"])] += 1
            totals[group] += 1
            if args.verbose and n_ref % 20000 == 0:
                log(f"[fate] traced {n_ref} references")
    if n_ref == 0:
        sys.exit(f"error: no reference rows read from {args.refs}")
    if n_unknown == n_ref:
        sys.exit(f"error: none of the {n_ref} reference seqids is a sequence name of this run "
                 f"(run has e.g. {', '.join(sorted(known)[:3])}); see --seqid-map")
    if n_unknown:
        log(f"[fate] warning: {n_unknown} of {n_ref} references are on sequences with no "
            f"LTR_peel candidate at all")
    print(f"# {n_ref} references, prefix {tracer.run.prefix}, match = reciprocal overlap >= "
          f"{tracer.min_ro:g}; last_stage = last stage holding a matching candidate")
    print("\t".join(["group", "last_stage", "stage_name", "loss_reason", "n", "pct_of_group"]))
    for (group, stage, reason), n in sorted(counts.items(), key=lambda kv: (kv[0][0], kv[0][1], -kv[1])):
        print("\t".join([group, str(stage), STAGE_NAMES[stage], reason, str(n),
                         f"{100.0 * n / totals[group]:.1f}"]))
    for rnd, lines in sorted(tracer.run.log_counts.items()):
        for line in lines:
            print(f"# log, round {rnd}: {line}")
    log(f"[fate] wrote {args.out}")


# ----------------------------------------------------------------------------
# candidate pool
# ----------------------------------------------------------------------------
CAND_COLUMNS = ["round", "seqid", "start", "end", "length", "fate", "last_stage", "order",
                "superfamily", "clade", "evidence", "has_domain", "n_hmm_hits", "n_ltr_hmm_hits",
                "hmm_genes", "ltr5_start", "ltr5_end", "ltr3_start", "ltr3_end", "identity", "k2p",
                "bitscore", "motif", "tsd", "tsd_offset", "parent_start", "parent_end", "callers",
                "caller_ltr5_len", "caller_ltr3_len", "caller_similarity", "pass2_status",
                "pass2_identity", "pass2_qcov", "pass2_tcov", "pass2_target", "conflict_winner",
                "conflict_kind", "family_rep", "family_size", "family_verdict", "final_id",
                "final_class", "final_confidence", "detail"]


def write_candidates(run, path, verbose=False):
    """Every bounded (stage 4) candidate of every round, one row each."""
    n_rows = 0
    with open(path, "w") as out:
        out.write("\t".join(CAND_COLUMNS) + "\n")
        for n in sorted(run.rounds):
            rnd = run.rounds[n]
            for key in sorted(rnd.bounded):
                stage, fate, det = run.bounded_fate(rnd, key)
                label = (run.class_of(rnd, key).split("/") + [".", ".", "."])[:3]
                rec = rnd.out.get(key) or rnd.k2l.get(key)
                row = dict.fromkeys(CAND_COLUMNS, NA)
                row.update(round=n, seqid=key[0], start=key[1], end=key[2],
                           length=key[2] - key[1] + 1, fate=fate, last_stage=stage,
                           order=label[0], superfamily=label[1], clade=label[2],
                           evidence=run.evidence(rnd, key), detail=";".join(det) or ".")
                hits = rnd.dom.get(key, [])
                row.update(has_domain=int(bool(hits)), n_hmm_hits=len(hits),
                           n_ltr_hmm_hits=sum("/LTR" in f"/{p}" for p, _ in hits),
                           hmm_genes=",".join(sorted({g for _, g in hits})) or ".")
                if rec:
                    if rec["ltr"]:
                        (row["ltr5_start"], row["ltr5_end"],
                         row["ltr3_start"], row["ltr3_end"]) = rec["ltr"]
                    for c in ("identity", "k2p", "bitscore", "motif", "tsd", "tsd_offset"):
                        row[c] = rec[c]
                elif key not in rnd.cls:
                    row["tsd"] = "."      # a TSD always gets a bounded element classified
                parent = rnd.parent_of(key)
                if parent:
                    raw = rnd.raw[parent]
                    l5s, l5e, l3s, l3e = raw["ltr"]
                    row.update(parent_start=parent[1], parent_end=parent[2],
                               callers=",".join(sorted(raw["callers"])),
                               caller_ltr5_len=l5e - l5s + 1, caller_ltr3_len=l3e - l3s + 1,
                               caller_similarity=f"{raw['sim']:g}")
                if key in rnd.pass2:
                    (row["pass2_status"], row["pass2_identity"], row["pass2_qcov"],
                     row["pass2_tcov"], row["pass2_target"]) = rnd.pass2[key]
                if key in rnd.conflicts:
                    row["conflict_winner"] = rnd.conflicts[key].get("kept", NA)
                    row["conflict_kind"] = rnd.conflicts[key].get("kind", NA)
                pooled = run.rejoined.get(key, key)
                rep = run.member2rep.get(pooled)
                if rep:
                    row.update(family_rep=key_str(rep), family_size=run.fam_size[rep],
                               family_verdict=run.fam_scores.get(rep, {}).get("verdict", "unscored"))
                if fate == "final" or (fate == "rejoined" and stage == 9):
                    final, _ = run.final_of(pooled)
                    if final:
                        attrs = run.gff[final]["attrs"]
                        row.update(final_id=key_str(final),
                                   final_class=attrs.get("classification", NA),
                                   final_confidence=attrs.get("confidence", NA))
                out.write("\t".join(str(row[c]) for c in CAND_COLUMNS) + "\n")
                n_rows += 1
    log(f"[fate] wrote {n_rows} bounded candidates to {path}")


# ----------------------------------------------------------------------------
# command line
# ----------------------------------------------------------------------------
def build_parser():
    ap = argparse.ArgumentParser(
        prog="fate.py", formatter_class=argparse.RawDescriptionHelpFormatter,
        description=__doc__,
        epilog="example:\n  fate.py --run-dir out/ACC.base --prefix ACC_LTRs --refs refs.tsv "
               "--ref-cols seqid,start,end --ref-keep class,div --group-by class --out fate.tsv")
    ap.add_argument("--run-dir", required=True,
                    help="folder of one run: holds intermediates.tar.gz (read in place) and/or "
                         "the kept LTR_peel files themselves")
    ap.add_argument("--prefix", required=True, help="the run's --out_prefix, e.g. ACC_LTRs")
    ap.add_argument("--run-prefix", default=None,
                    help="prefix of the pooled files (_all_ltr, _fpcheck) when several genomes "
                         "were run together (default: --prefix)")
    ap.add_argument("--refs", help="tab-separated reference elements, first line = column names")
    ap.add_argument("--ref-cols", default="seqid,start,end",
                    help="names of the sequence, start and end columns, 1-based inclusive "
                         "(default seqid,start,end)")
    ap.add_argument("--ref-ltr-cols", default=None,
                    help="names of four columns: left LTR start,end and right LTR start,end "
                         "(optional; turns on ltr_last_stage)")
    ap.add_argument("--ref-keep", default=None,
                    help="comma-separated reference columns to copy to the output")
    ap.add_argument("--ref-no-header", action="store_true",
                    help="the reference file has no header; give columns as 1-based numbers")
    ap.add_argument("--seqid-map", default=None,
                    help="two-column file, reference sequence name <tab> name used in the run")
    ap.add_argument("--out", help="per-reference output table (needed with --refs)")
    ap.add_argument("--group-by", default=None,
                    help="reference column to split the summary by (e.g. class)")
    ap.add_argument("--group-bins", default=None,
                    help="with --group-by on a numeric column: bin edges, e.g. 0,5,10,20")
    ap.add_argument("--min-ro", type=float, default=0.8,
                    help="reciprocal overlap for a match (default 0.8)")
    ap.add_argument("--min-cover", type=float, default=0.5,
                    help="fraction of the reference a candidate must cover for the looser "
                         "cover_* columns (default 0.5)")
    ap.add_argument("--candidates-out", default=None,
                    help="also write every bounded (stage 4) candidate with its Kmer2LTR "
                         "fields, classification, evidence, family and fate. Kmer2LTR fields "
                         "exist only for classified candidates (LTR_peel keeps no others)")
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="report the tables read, per-stage counts and sanity checks")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    if not args.refs and not args.candidates_out:
        sys.exit("error: give --refs with --out, --candidates-out, or both")
    if args.refs and not args.out:
        sys.exit("error: --refs needs --out")
    if not os.path.isdir(args.run_dir):
        sys.exit(f"error: no such folder: {args.run_dir}")
    if not (0 < args.min_ro <= 1 and 0 < args.min_cover <= 1):
        sys.exit("error: --min-ro and --min-cover must be in (0, 1]")
    run = Run(args.prefix, args.run_prefix).load(args.run_dir, args.verbose)
    if args.candidates_out:
        write_candidates(run, args.candidates_out, args.verbose)
    if args.refs:
        run_refs(Tracer(run, args.min_ro, args.min_cover), args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
