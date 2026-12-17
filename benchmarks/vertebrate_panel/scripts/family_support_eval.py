#!/usr/bin/env python3
"""family_support_eval.py: post hoc test of a "family support" evidence rule for LTR_peel.

Rule under test. A bounded candidate that the current rules drop as "unclassified" is admitted
when at least K other candidates, at K different loci, are homologous to it over an LTR AND
over a good share of the internal region. A chance pair of SINE or LINE pieces shares "LTR"
homology with many loci but not the sequence in between.

Three steps (the alignment itself is run by hand between prep and pairs, see the example):

  prep   cut the candidate pool out of a finished run: whole-element FASTA (targets.fa, and
         queries.NNN.fa chunks) plus parts.tsv with each candidate's two LTR lengths. LTR
         lengths come from Kmer2LTR where the run kept them (classified candidates) and else
         from the caller's LTR pair, shortened by what re-bounding trimmed off that end.
  pairs  reduce an all-against-all PAF (stdin, grouped by query as minimap2 writes it) to one
         row per query/target pair: bp of the query's internal region aligned to the target's
         internal region (and the reverse), and the best aligned share of an LTR pair.
         Alignment blocks are projected between the two elements by linear interpolation.
         Pairs at the same locus (same sequence, closer than --locus-dist) are dropped.
  eval   support of a candidate at coverage X = number of loci (supporters closer than
         --locus-dist to each other count once) holding a candidate whose LTR aligns to
         its LTR over >= --ltr-cov of the shorter LTR and whose internal region aligns over
         >= X of the shorter internal region (cov mode "shorter") or of both ("both").
         --min-dv leaves out near-identical supporters (segmental duplications).
         --min-spec also asks that, of the partners whose LTR aligns, at least this share
         align over the internal region too (a LINE piece finds its "LTR" at far more loci).
         --max-near rejects a candidate with more than this many pool candidates that lie
         within --locus-dist of it, do not overlap it, and share any alignment with it
         (a rough flag for tandem arrays such as satellite higher-order repeats).
         --veto-pairs/--veto-parts name a second set of pair tables: the same queries aligned
         to candidates the pipeline classified to a non-LTR order (prep --fates non_LTR_order
         makes their FASTA and parts table). A candidate is rejected when more than
         --max-veto-frac of all its partners (LTR and internal both aligned) are such
         candidates, that is when its family is one the pipeline already calls LINE.
         For every K, X and mode: reference elements lost as "unclassified" that have an
         admitted candidate (reciprocal overlap >= 0.8), unclassified candidates admitted,
         and the RepeatMasker class of their two LTRs, per candidate and per locus (overlapping
         admitted candidates count once, labelled by the best supported one; loci_new are
         those that touch no call of the current rules).

Example:
  family_support_eval.py prep --cands results/X/cands.tsv.gz --run-dir out/X \\
      --fate-tsv results/X/fate.tsv --out-dir work
  minimap2 -k13 -w5 -d work/targets.mmi work/targets.fa
  minimap2 -t16 -D -P -f1000 -e0 -m30 -r2000 work/targets.mmi work/queries.000.fa \\
      | family_support_eval.py pairs --parts work/parts.tsv --chunk 0 \\
            -o work/pairs.000.tsv.gz --queries-out work/qsum.000.tsv
  family_support_eval.py eval --parts work/parts.tsv --pairs 'work/pairs.*.tsv.gz' \\
      --qsum 'work/qsum.*.tsv' --fate-tsv results/X/fate.tsv --rm-out refs/X.out.gz \\
      --out-dir results/X.famsupport

All genome coordinates are 1-based inclusive. PAF coordinates are 0-based half-open.
"""
import argparse
import collections
import csv
import glob
import gzip
import itertools
import os
import random
import re
import sys
import tarfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fate as fate_mod  # noqa: E402  (IntervalIndex, overlap_stats)
import score_refs  # noqa: E402  (RepeatMasker labelling, divergence bins)

VERBOSE = False
PARTS_COLS = ["id", "round", "seqid", "start", "end", "fate", "evidence", "has_domain", "seq_len",
              "ltr5_len", "ltr3_len", "int_len", "ltr_src", "chunk", "lost_ref"]
PAIR_COLS = ["q", "t", "int_q_bp", "int_t_bp", "ltr_frac", "ltr_bp", "dv", "n_rec"]
QSUM_COLS = ["q", "n_rec", "n_far", "n_same_locus", "n_ltr", "n_int", "n_both"]
LABELS = ("both_LTR", "any_LINE", "both_SINE", "both_none", "other")
BOUNDED_RE = re.compile(r"_r(\d+)\.work/[^/]*_r\d+\.bounded\.fa(\.gz)?$")


def log(msg, verbose=False):
    if not verbose or VERBOSE:
        print(f"[family_support] {msg}", file=sys.stderr, flush=True)


def die(msg):
    sys.exit(f"[family_support] ERROR: {msg}")


def xopen(path, mode="rt"):
    try:
        return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)
    except OSError as e:
        die(f"cannot open {path}: {e.strerror}")


def read_tsv(path):
    with xopen(path) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


# ----------------------------------------------------------------------------
# small pure functions (tested)
# ----------------------------------------------------------------------------
def ltr_lengths(row):
    """(ltr5_len, ltr3_len, source) of one cands.tsv row.

    Kmer2LTR coordinates when present. Otherwise the caller's LTR lengths minus what
    re-bounding trimmed from that end; if that leaves < 50 bp the caller length is kept."""
    try:
        l5 = int(row["ltr5_end"]) - int(row["ltr5_start"]) + 1
        l3 = int(row["ltr3_end"]) - int(row["ltr3_start"]) + 1
        return l5, l3, "k2l"
    except (KeyError, ValueError):
        pass
    try:
        c5, c3 = int(row["caller_ltr5_len"]), int(row["caller_ltr3_len"])
        t5 = max(0, int(row["start"]) - int(row["parent_start"]))
        t3 = max(0, int(row["parent_end"]) - int(row["end"]))
    except (KeyError, ValueError):
        return None
    return (c5 - t5 if c5 - t5 >= 50 else c5), (c3 - t3 if c3 - t3 >= 50 else c3), "caller"


def union_len(ivs):
    """Total length covered by half-open intervals."""
    tot, end = 0.0, None
    for a, b in sorted(ivs):
        if end is None or a > end:
            tot += b - a
            end = b
        elif b > end:
            tot += b - end
            end = b
    return tot


def part_overlap(rec, qpart, tpart):
    """Part of one alignment block that lies in qpart on the query and in tpart on the target.

    rec = (qs, qe, ts, te, strand), parts are half-open (a, b). The block is treated as a
    straight line between its corners. Returns ((qa, qb), (ta, tb)) or None."""
    qs, qe, ts, te, strand = rec
    a, b = max(qs, qpart[0]), min(qe, qpart[1])
    if a >= b or qe <= qs or te <= ts:
        return None
    scale = (te - ts) / (qe - qs)
    if strand == "+":
        ta, tb = ts + (a - qs) * scale, ts + (b - qs) * scale
    else:
        ta, tb = te - (b - qs) * scale, te - (a - qs) * scale
    ua, ub = max(ta, tpart[0]), min(tb, tpart[1])
    if ua >= ub:
        return None
    if strand == "+":
        qa, qb = qs + (ua - ts) / scale, qs + (ub - ts) / scale
    else:
        qa, qb = qs + (te - ub) / scale, qs + (te - ua) / scale
    return (qa, qb), (ua, ub)


def element_parts(p):
    """Half-open (5' LTR, internal, 3' LTR) intervals on the element sequence."""
    n, l5, l3 = p["seq_len"], p["ltr5_len"], p["ltr3_len"]
    return (0, l5), (l5, n - l3), (n - l3, n)


def pair_stats(recs, qp, tp):
    """Reduce the blocks of one query/target pair.

    Returns (int_q_bp, int_t_bp, ltr_frac, ltr_bp, dv): internal-to-internal aligned bp on
    either element, the best share of the shorter LTR aligned LTR-to-LTR (any of the four
    LTR pairings) with its bp, and the block-length-weighted divergence (NA if unknown)."""
    q5, qi, q3 = element_parts(qp)
    t5, ti, t3 = element_parts(tp)
    iq, it = [], []
    ltr = collections.defaultdict(list)
    dv_sum = dv_w = 0.0
    for qs, qe, ts, te, strand, dv in recs:
        rec = (qs, qe, ts, te, strand)
        got = part_overlap(rec, qi, ti)
        if got:
            iq.append(got[0])
            it.append(got[1])
        for a, qa in ((5, q5), (3, q3)):
            for b, tb in ((5, t5), (3, t3)):
                got = part_overlap(rec, qa, tb)
                if got:
                    ltr[(a, b)].append(got[0])
        if dv is not None:
            dv_sum += dv * (qe - qs)
            dv_w += qe - qs
    best_frac = best_bp = 0.0
    for (a, b), ivs in ltr.items():
        bp = union_len(ivs)
        short = min(qp[f"ltr{a}_len"], tp[f"ltr{b}_len"])
        frac = min(1.0, bp / short) if short > 0 else 0.0
        if (frac, bp) > (best_frac, best_bp):
            best_frac, best_bp = frac, bp
    return union_len(iq), union_len(it), best_frac, best_bp, (dv_sum / dv_w if dv_w else None)


def same_locus(a, b, dist):
    """Two candidates on one sequence that overlap or lie closer than dist bp."""
    return a["seqid"] == b["seqid"] and a["start"] <= b["end"] + dist and b["start"] <= a["end"] + dist


def count_loci(items, dist):
    """Number of loci among (seqid, start, end) items; items closer than dist chain into one."""
    n, last = 0, None
    for sid, s, e in sorted(items):
        if last is None or sid != last[0] or s > last[1] + dist:
            n += 1
            last = [sid, e]
        else:
            last[1] = max(last[1], e)
    return n


def int_cov(int_q_bp, int_t_bp, qlen, tlen, mode):
    """Internal coverage of a pair: share of the shorter internal ('shorter') or of both ('both')."""
    fq = min(1.0, int_q_bp / qlen) if qlen > 0 else 0.0
    ft = min(1.0, int_t_bp / tlen) if tlen > 0 else 0.0
    if mode == "both":
        return min(fq, ft)
    return fq if qlen <= tlen else ft


def passes(support, n_both, n_ltr, k, min_spec=0.0, near=0, max_near=-1, n_veto=0, max_veto_frac=1.0):
    """The rule: >= k supporting loci and, with min_spec, n_both / n_ltr >= min_spec, where n_ltr
    partners align over an LTR and n_both of them over the internal region as well. With
    max_near >= 0, at most that many homologous non-overlapping neighbours. n_veto partners
    of a non-LTR order may be at most max_veto_frac of all partners."""
    if support < k or (0 <= max_near < near):
        return False
    if n_veto and n_veto / (n_veto + n_both) > max_veto_frac:
        return False
    return min_spec <= 0 or (n_ltr > 0 and min(1.0, n_both / n_ltr) >= min_spec)


def locus_reps(cands, score):
    """One representative per group of overlapping candidates: the one with the highest score(c),
    then the longest. Stands in for the single call that overlap resolution would keep."""
    reps, cur, end = [], None, None
    for c in sorted(cands, key=lambda c: (c["seqid"], c["start"], c["end"])):
        rank = (score(c), c["end"] - c["start"])
        if cur is None or c["seqid"] != cur[1]["seqid"] or c["start"] > end:
            if cur:
                reps.append(cur[1])
            cur, end = (rank, c), c["end"]
        else:
            end = max(end, c["end"])
            if rank > cur[0]:
                cur = (rank, c)
    if cur:
        reps.append(cur[1])
    return reps


def pair_label(left, right):
    """Label of an LTR pair from the RepeatMasker broad class of each LTR."""
    if left == right == "LTR":
        return "both_LTR"
    if "LINE" in (left, right):
        return "any_LINE"
    if left == right == "SINE":
        return "both_SINE"
    if left == right == "none":
        return "both_none"
    return "other"


# ----------------------------------------------------------------------------
# tables
# ----------------------------------------------------------------------------
def load_parts(paths):
    """Candidates of one or more parts tables by id; is_query marks those of the first table."""
    parts = {}
    for i, path in enumerate([paths] if isinstance(paths, str) else paths):
        n = len(parts)
        for r in read_tsv(path):
            for c in ("round", "start", "end", "seq_len", "ltr5_len", "ltr3_len", "int_len", "chunk"):
                r[c] = int(r[c])
            r["is_query"] = i == 0
            parts.setdefault(r["id"], r)
        if len(parts) == n:
            die(f"{path}: no candidates read")
    return parts


def load_lost_refs(path, reason="unclassified"):
    """Strict reference rows of fate.tsv, each with lost = (loss_reason == reason)."""
    refs = []
    for r in read_tsv(path):
        try:
            refs.append({"seqid": r["ref_seqid"], "start": int(r["ref_start"]), "end": int(r["ref_end"]),
                         "cls": r["rm_class"], "bin": score_refs.div_bin(float(r["div_mean"])),
                         "lost": r["loss_reason"] == reason, "reason": r["loss_reason"]})
        except (KeyError, ValueError):
            die(f"{path}: needs columns ref_seqid ref_start ref_end rm_class div_mean loss_reason")
    if not refs:
        die(f"{path}: no reference rows")
    return refs


def match_refs(refs, cands, min_ro=0.8):
    """For each reference, the ids of the candidates with reciprocal overlap >= min_ro."""
    idx = fate_mod.IntervalIndex()
    for c in cands:
        idx.add((c["seqid"], c["start"], c["end"]), c["id"])
    idx.build()
    out = []
    for r in refs:
        out.append([cid for cid, s, e in idx.overlapping(r["seqid"], r["start"], r["end"])
                    if fate_mod.overlap_stats(r["start"], r["end"], s, e)[1] >= min_ro])
    return out


# ----------------------------------------------------------------------------
# prep
# ----------------------------------------------------------------------------
def iter_fasta(fh):
    name, seq = None, []
    for line in fh:
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def iter_bounded(run_dir):
    """Yield (round, header, sequence) of every bounded candidate, from intermediates.tar.gz
    (read in place) or from loose *_rN.work/*_rN.bounded.fa.gz files under run_dir."""
    tar = run_dir if os.path.isfile(run_dir) else os.path.join(run_dir, "intermediates.tar.gz")
    if os.path.isfile(tar):
        with tarfile.open(tar, "r:*") as tf:
            for m in tf:
                hit = BOUNDED_RE.search(m.name)
                if not hit or not m.isfile():
                    continue
                raw = tf.extractfile(m)
                fh = gzip.open(raw, "rt") if m.name.endswith(".gz") else (ln.decode() for ln in raw)
                for name, seq in iter_fasta(fh):
                    yield int(hit.group(1)), name, seq
        return
    files = [f for f in glob.glob(os.path.join(run_dir, "*.work", "*.bounded.fa*")) if BOUNDED_RE.search(f)]
    if not files:
        die(f"{run_dir}: no intermediates.tar.gz and no *_rN.work/*_rN.bounded.fa.gz")
    for f in sorted(files):
        with xopen(f) as fh:
            for name, seq in iter_fasta(fh):
                yield int(BOUNDED_RE.search(f).group(1)), name, seq


def cmd_prep(a):
    fates = set(a.fates.split(","))
    want, n_noltr = {}, 0
    for r in read_tsv(a.cands):
        if r["fate"] not in fates:
            continue
        got = ltr_lengths(r)
        if got is None:
            n_noltr += 1
            continue
        key = (int(r["round"]), r["seqid"], int(r["start"]), int(r["end"]))
        want[key] = {"id": f"r{key[0]}|{key[1]}:{key[2]}-{key[3]}", "round": key[0], "seqid": key[1], "start": key[2],
                     "end": key[3], "fate": r["fate"], "evidence": r["evidence"], "has_domain": r["has_domain"],
                     "ltr5_len": got[0], "ltr3_len": got[1], "ltr_src": got[2], "lost_ref": 0}
    if not want:
        die(f"{a.cands}: no candidate with fate in {sorted(fates)}")
    log(f"{len(want)} candidates with fate {'/'.join(sorted(fates))}; {n_noltr} without LTR lengths skipped")

    first = set()
    if a.fate_tsv:
        refs = [r for r in load_lost_refs(a.fate_tsv) if r["lost"]]
        pool = [c for c in want.values() if c["fate"] == "unclassified"]
        for ids in match_refs(refs, pool):
            first.update(ids)
        for c in want.values():
            c["lost_ref"] = int(c["id"] in first)
        first.update(c["id"] for c in want.values() if c["fate"] != "unclassified")
        log(f"chunk 0 holds {len(first)} candidates (matches of lost references, and admitted ones)")

    # chunk 0 = priority set; the rest shuffled, so finished chunks are a random sample of the pool
    rest = sorted(c["id"] for c in want.values() if c["id"] not in first)
    random.Random(a.seed).shuffle(rest)
    n_rest = max(1, a.chunks - (1 if first else 0))
    chunk_of = dict.fromkeys(first, 0)
    for k, cid in enumerate(rest):
        chunk_of[cid] = (1 if first else 0) + k * n_rest // max(1, len(rest))

    os.makedirs(a.out_dir, exist_ok=True)
    n_chunks = max(chunk_of.values()) + 1
    qfh = [open(os.path.join(a.out_dir, f"queries.{i:03d}.fa"), "w") for i in range(n_chunks)]
    seen, n_short, bp = set(), 0, 0
    with open(os.path.join(a.out_dir, "targets.fa"), "w") as tfh, \
            open(os.path.join(a.out_dir, "parts.tsv"), "w") as pfh:
        pfh.write("\t".join(PARTS_COLS) + "\n")
        for rnd, name, seq in iter_bounded(a.run_dir):
            got = fate_mod.parse_locus(name)
            if not got:
                continue
            key = (rnd,) + got[0]
            c = want.get(key)
            if c is None or key in seen:
                continue
            seen.add(key)
            n, l5, l3 = len(seq), c["ltr5_len"], c["ltr3_len"]
            inner = seq[l5:n - l3] if l5 + l3 < n else ""
            int_len = len(inner) - inner.count("N") - inner.count("n")    # later rounds are N-masked
            if l5 < 1 or l3 < 1 or int_len < a.min_internal:
                n_short += 1
                continue
            c.update(seq_len=n, int_len=int_len, chunk=chunk_of[c["id"]])
            pfh.write("\t".join(str(c[k]) for k in PARTS_COLS) + "\n")
            rec = f">{c['id']}\n{seq}\n"
            tfh.write(rec)
            qfh[c["chunk"]].write(rec)
            bp += n
    for fh in qfh:
        fh.close()
    missing = len(want) - len(seen)
    if missing:
        log(f"warning: {missing} candidates have no sequence in {a.run_dir}")
    log(f"wrote {len(seen) - n_short} candidates ({bp / 1e6:.1f} Mb) to {a.out_dir} in {n_chunks} query chunks; "
        f"{n_short} skipped (internal < {a.min_internal} bp)")


# ----------------------------------------------------------------------------
# pairs
# ----------------------------------------------------------------------------
def iter_paf(fh):
    """(qname, tname, (qs, qe, ts, te, strand, dv)) per PAF line; malformed lines are skipped."""
    for line in fh:
        f = line.split("\t")
        if len(f) < 12:
            continue
        try:
            rec = [int(f[2]), int(f[3]), int(f[7]), int(f[8]), f[4], None]
        except ValueError:
            continue
        for tag in f[12:]:
            if tag.startswith("dv:f:") or tag.startswith("de:f:"):
                rec[5] = float(tag[5:])
                break
        yield f[0], f[5], tuple(rec)


def cmd_pairs(a):
    parts = load_parts(a.parts)
    fh = sys.stdin if a.paf == "-" else xopen(a.paf)
    seen, n_pairs, n_skip = set(), 0, 0
    with xopen(a.out, "wt") as out, open(a.queries_out, "w") as qout:
        out.write("\t".join(PAIR_COLS) + "\n")
        qout.write("\t".join(QSUM_COLS) + "\n")
        for q, group in itertools.groupby(iter_paf(fh), key=lambda x: x[0]):
            qp = parts.get(q)
            if qp is None or q in seen:      # unknown name, or a query split over two blocks
                n_skip += 1
                for _ in group:
                    pass
                continue
            seen.add(q)
            by_t = collections.defaultdict(list)
            n_rec = 0
            for _, t, rec in group:
                n_rec += 1
                if t != q:
                    by_t[t].append(rec)
            cnt = collections.Counter()
            for t, recs in by_t.items():
                tp = parts.get(t)
                if tp is None:
                    continue
                if same_locus(qp, tp, a.locus_dist):
                    cnt["same"] += 1
                    continue
                cnt["far"] += 1
                iq, it, lf, lb, dv = pair_stats(recs, qp, tp)
                has_ltr = lf >= a.ltr_cov
                has_int = int_cov(iq, it, qp["int_len"], tp["int_len"], "shorter") >= a.min_x
                cnt["ltr"] += has_ltr
                cnt["int"] += has_int
                cnt["both"] += has_ltr and has_int
                if lb > 0 and iq > 0:
                    out.write(f"{q}\t{t}\t{iq:.0f}\t{it:.0f}\t{lf:.3f}\t{lb:.0f}\t"
                              f"{'NA' if dv is None else format(dv, '.4f')}\t{len(recs)}\n")
                    n_pairs += 1
            qout.write(f"{q}\t{n_rec}\t{cnt['far']}\t{cnt['same']}\t{cnt['ltr']}\t{cnt['int']}\t{cnt['both']}\n")
            log(f"{q}: {n_rec} blocks, {cnt['far']} far targets, {cnt['both']} with LTR and internal", verbose=True)
        # queries of this chunk that minimap2 reported nothing for
        for cid, p in parts.items():
            if cid not in seen and p["is_query"] and (a.chunk is None or p["chunk"] == a.chunk):
                qout.write(f"{cid}\t0\t0\t0\t0\t0\t0\n")
    log(f"{len(seen)} queries with hits, {n_pairs} pairs kept" + (f", {n_skip} query groups skipped" if n_skip else ""))


# ----------------------------------------------------------------------------
# eval
# ----------------------------------------------------------------------------
def label_parts(parts, rm_out):
    """RepeatMasker broad class of each candidate's left LTR, right LTR and internal region."""
    by_seq = collections.defaultdict(list)
    for p in parts.values():
        by_seq[p["seqid"]].append(p)
    hits, seen, n = score_refs.load_rm_hits(rm_out, by_seq)
    lost = set(by_seq) - seen
    if lost:
        die(f"{rm_out}: no records for sequence(s) {', '.join(sorted(lost)[:5])}")
    log(f"{n} RepeatMasker records read", verbose=True)
    for sid, ps in by_seq.items():
        idx = score_refs.Index(hits.get(sid, []))
        for p in ps:
            s, e, l5, l3 = p["start"], p["end"], p["ltr5_len"], p["ltr3_len"]
            lab = [score_refs.label_interval(idx, s, s + l5 - 1), score_refs.label_interval(idx, e - l3 + 1, e),
                   score_refs.label_interval(idx, s + l5, e - l3)]
            p["rmL"], p["rmR"], p["rmI"] = (x["broad"] for x in lab)
            p["famL"], p["famR"], p["famI"] = (x["fam"] for x in lab)
            p["label"] = pair_label(p["rmL"], p["rmR"])


def support_table(parts, pair_files, xs, modes, ltr_cov, dist, min_dv=0.0):
    """support[id][(mode, x)] = number of supporting loci; also the median supporter divergence
    and n_both[id][(mode, x)] = number of supporting candidates (before merging into loci).

    With min_dv, a partner whose alignment divergence is known and below it does not count
    (near-identical copies are what a segmental duplication leaves, not an old family)."""
    sup, med_dv, n_both = {}, {}, {}
    xs = sorted(xs)

    def rows():
        for f in pair_files:
            yield from read_tsv(f)

    for q, group in itertools.groupby(rows(), key=lambda r: r["q"]):
        qp = parts.get(q)
        if qp is None:
            continue
        loci = collections.defaultdict(list)
        dvs = []
        for r in group:
            tp = parts.get(r["t"])
            if tp is None or float(r["ltr_frac"]) < ltr_cov or same_locus(qp, tp, dist):
                continue
            if min_dv and r["dv"] != "NA" and float(r["dv"]) < min_dv:
                continue
            for mode in modes:
                cov = int_cov(float(r["int_q_bp"]), float(r["int_t_bp"]), qp["int_len"], tp["int_len"], mode)
                for x in xs:
                    if cov >= x:
                        loci[(mode, x)].append((tp["seqid"], tp["start"], tp["end"]))
                if mode == modes[0] and cov >= xs[0] and r["dv"] != "NA":
                    dvs.append(float(r["dv"]))
        sup[q] = {k: count_loci(v, dist) for k, v in loci.items()}
        n_both[q] = {k: len(v) for k, v in loci.items()}
        if dvs:
            dvs.sort()
            med_dv[q] = dvs[len(dvs) // 2]
    return sup, med_dv, n_both


def mix(cands):
    c = collections.Counter(p["label"] for p in cands)
    n = len(cands)
    return [f"{100 * c[k] / n:.1f}" if n else "NA" for k in LABELS]


def cmd_eval(a):
    ks = sorted(int(v) for v in a.k.split(","))
    xs = sorted(float(v) for v in a.x.split(","))
    modes = a.cov_mode.split(",")
    parts = load_parts(a.parts)
    pair_files = sorted(f for g in a.pairs for f in glob.glob(g))
    if not pair_files:
        die(f"no pair table matches {a.pairs}")
    done, near = {}, {}               # query -> partners whose LTR aligns; same-locus hits
    for f in sorted(f for g in a.qsum for f in glob.glob(g)):
        for r in read_tsv(f):
            done[r["q"]], near[r["q"]] = int(r["n_ltr"]), int(r["n_same_locus"])
    if not done:
        die(f"no query summary matches {a.qsum}")
    log(f"{len(done)} of {len(parts)} candidates were aligned as queries ({len(pair_files)} pair tables)")
    label_parts(parts, a.rm_out)
    sup, med_dv, n_both = support_table(parts, pair_files, xs, modes, a.ltr_cov, a.locus_dist, a.min_dv)

    # homologous neighbours = same-locus candidates with a hit, minus those that overlap the candidate
    pool_idx = fate_mod.IntervalIndex()
    for p in parts.values():
        pool_idx.add((p["seqid"], p["start"], p["end"]), p["id"])
    pool_idx.build()
    for p in parts.values():
        if p["id"] in done:
            n_ovl = len(pool_idx.overlapping(p["seqid"], p["start"], p["end"])) - 1
            near[p["id"]] = max(0, near[p["id"]] - n_ovl)

    # partners among candidates of a non-LTR order (same LTR and internal criteria, no divergence floor)
    n_veto = {}
    if a.veto_pairs:
        veto_files = sorted(f for g in a.veto_pairs for f in glob.glob(g))
        if not veto_files or not a.veto_parts:
            die("--veto-pairs matched no file, or --veto-parts is missing")
        _, _, n_veto = support_table(load_parts([a.parts, a.veto_parts]), veto_files, xs, modes, a.ltr_cov,
                                     a.locus_dist)
        log(f"{sum(bool(v) for v in n_veto.values())} candidates have a partner of a non-LTR order")

    def admit(p, key, k):
        return passes(sup.get(p["id"], {}).get(key, 0), n_both.get(p["id"], {}).get(key, 0), done[p["id"]],
                      k, a.min_spec, near[p["id"]], a.max_near, n_veto.get(p["id"], {}).get(key, 0),
                      a.max_veto_frac)

    uncl = [p for p in parts.values() if p["fate"] == "unclassified" and p["id"] in done]
    final = [p for p in parts.values() if p["fate"] == "final" and p["id"] in done]
    n_uncl_all = sum(p["fate"] == "unclassified" for p in parts.values())
    refs = load_lost_refs(a.fate_tsv)
    lost = [r for r in refs if r["lost"]]
    lost_ids = match_refs(lost, uncl, a.min_ro)
    all_ids = match_refs(refs, uncl, a.min_ro)
    ref_cands = {i for ids in all_ids for i in ids}
    n_eval = sum(bool(ids) for ids in lost_ids)
    log(f"{len(refs)} strict references, {len(lost)} lost as unclassified, {n_eval} of those have an aligned "
        f"unclassified candidate; {len(uncl)} of {n_uncl_all} unclassified candidates aligned")
    final_idx = fate_mod.IntervalIndex()
    for p in parts.values():
        if p["fate"] == "final":
            final_idx.add((p["seqid"], p["start"], p["end"]), p["id"])
    final_idx.build()

    os.makedirs(a.out_dir, exist_ok=True)
    scale = n_uncl_all / len(uncl) if uncl else 0.0
    with open(os.path.join(a.out_dir, "summary.tsv"), "w") as out, \
            open(os.path.join(a.out_dir, "rescued_by_bin.tsv"), "w") as bout:
        out.write("\t".join(["cov_mode", "X", "K", "refs_all", "refs_lost_unclassified", "refs_lost_evaluated",
                             "refs_rescued", "rescued_pct_of_lost", "rescued_pct_of_all", "cands_evaluated",
                             "cands_admitted", "cands_admitted_scaled", "loci_admitted", "loci_new",
                             "admitted_match_any_ref_pct"] + [f"{k}_pct" for k in LABELS]
                            + [f"loci_{k}_pct" for k in LABELS] + ["final_evaluated", "final_supported_pct", "final_domain_supported_pct"]) + "\n")
        bout.write("\t".join(["cov_mode", "X", "K", "group", "value", "refs_all", "refs_lost_unclassified",
                              "refs_rescued", "rescued_pct_of_lost", "rescued_pct_of_all"]) + "\n")
        # yardstick rows: what the current rules admit, and the whole unclassified pool
        for name, S in (("current_rules_final", final), ("all_unclassified", uncl)):
            out.write("\t".join([name, "NA", "NA", str(len(refs)), str(len(lost)), str(n_eval), "NA", "NA", "NA",
                                 str(len(S)), str(len(S)), "NA", "NA", "NA",
                                 f"{100 * sum(p['id'] in ref_cands for p in S) / len(S):.1f}" if S and name != "current_rules_final" else "NA"]
                                + mix(S) + mix(locus_reps(S, lambda p: 0)) + ["NA", "NA", "NA"]) + "\n")
        for mode in modes:
            for x in xs:
                for k in ks:
                    adm = [p for p in uncl if admit(p, (mode, x), k)]
                    adm_ids = {p["id"] for p in adm}
                    resc = [bool(adm_ids.intersection(ids)) for ids in lost_ids]
                    reps = locus_reps(adm, lambda p, key=(mode, x): sup[p["id"]][key])
                    new = sum(not final_idx.overlapping(p["seqid"], p["start"], p["end"]) for p in reps)
                    fin = [p for p in final if admit(p, (mode, x), k)]
                    fdom = [p for p in final if p["has_domain"] == "1"]
                    fdom_ok = [p for p in fin if p["has_domain"] == "1"]
                    out.write("\t".join(
                        [mode, f"{x:g}", str(k), str(len(refs)), str(len(lost)), str(n_eval), str(sum(resc)),
                         f"{100 * sum(resc) / len(lost):.1f}" if lost else "NA", f"{100 * sum(resc) / len(refs):.2f}",
                         str(len(uncl)), str(len(adm)), f"{len(adm) * scale:.0f}", str(len(reps)), str(new),
                         f"{100 * len(adm_ids & ref_cands) / len(adm):.1f}" if adm else "NA"] + mix(adm) + mix(reps)
                        + [str(len(final)), f"{100 * len(fin) / len(final):.1f}" if final else "NA",
                           f"{100 * len(fdom_ok) / len(fdom):.1f}" if fdom else "NA"]) + "\n")
                    for grp, key in (("div_bin", "bin"), ("rm_class", "cls")):
                        n_all = collections.Counter(r[key] for r in refs)
                        n_lost = collections.Counter(r[key] for r in lost)
                        n_res = collections.Counter(r[key] for r, ok in zip(lost, resc) if ok)
                        order = score_refs.DIV_LABELS if grp == "div_bin" else sorted(n_all)
                        for v in order:
                            if not n_all[v]:
                                continue
                            bout.write("\t".join(
                                [mode, f"{x:g}", str(k), grp, v, str(n_all[v]), str(n_lost[v]), str(n_res[v]),
                                 f"{100 * n_res[v] / n_lost[v]:.1f}" if n_lost[v] else "NA",
                                 f"{100 * n_res[v] / n_all[v]:.2f}"]) + "\n")

    keys = [(m, x) for m in modes for x in xs]
    lost_c = {i for ids in lost_ids for i in ids}
    with gzip.open(os.path.join(a.out_dir, "candidates.tsv.gz"), "wt") as out:
        out.write("\t".join(["id", "round", "seqid", "start", "end", "fate", "evidence", "has_domain", "seq_len",
                             "ltr5_len", "ltr3_len", "int_len", "ltr_src", "rm_ltrL", "rm_ltrR", "rm_int",
                             "fam_ltrL", "fam_ltrR", "fam_int", "label", "matches_ref", "matches_lost_ref",
                             "median_dv", "ltr_partners", "near_hits"] + [f"support_{m}_{x:g}" for m, x in keys]
                            + [f"partners_{m}_{x:g}" for m, x in keys]
                            + ([f"veto_partners_{m}_{x:g}" for m, x in keys] if a.veto_pairs else [])) + "\n")
        for p in sorted(uncl + final, key=lambda p: (p["seqid"], p["start"], p["end"], p["round"])):
            s, nb = sup.get(p["id"], {}), n_both.get(p["id"], {})
            out.write("\t".join(str(v) for v in (
                [p[c] for c in ("id", "round", "seqid", "start", "end", "fate", "evidence", "has_domain", "seq_len",
                                "ltr5_len", "ltr3_len", "int_len", "ltr_src", "rmL", "rmR", "rmI", "famL", "famR",
                                "famI", "label")]
                + [int(p["id"] in ref_cands), int(p["id"] in lost_c),
                   f"{med_dv[p['id']]:.4f}" if p["id"] in med_dv else "NA", done[p["id"]], near[p["id"]]]
                + [s.get(k, 0) for k in keys] + [nb.get(k, 0) for k in keys]
                + ([n_veto.get(p["id"], {}).get(k, 0) for k in keys] if a.veto_pairs else []))) + "\n")
    log(f"wrote summary.tsv, rescued_by_bin.tsv and candidates.tsv.gz to {a.out_dir}")


# ----------------------------------------------------------------------------
# command line
# ----------------------------------------------------------------------------
def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-v", "--verbose", action="store_true", help="per-step progress on stderr")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("prep", help="write the candidate FASTA chunks and parts.tsv")
    p.add_argument("--cands", required=True, help="fate.py candidate table (cands.tsv[.gz])")
    p.add_argument("--run-dir", required=True, help="run folder (or its intermediates.tar.gz) with the bounded FASTA")
    p.add_argument("--out-dir", required=True, help="folder for targets.fa, queries.NNN.fa, parts.tsv")
    p.add_argument("--fates", default="unclassified,final", help="candidate fates to pool [%(default)s]")
    p.add_argument("--fate-tsv", help="fate.tsv; matches of references lost as unclassified go to chunk 0")
    p.add_argument("--min-internal", type=int, default=100, help="skip candidates with a shorter internal region [%(default)s]")
    p.add_argument("--chunks", type=int, default=20, help="number of query chunks [%(default)s]")
    p.add_argument("--seed", type=int, default=1, help="seed of the chunk shuffle [%(default)s]")
    p.set_defaults(func=cmd_prep)

    p = sub.add_parser("pairs", help="reduce an all-against-all PAF to one row per pair")
    p.add_argument("--parts", required=True, nargs="+",
                   help="parts.tsv from prep: the queries' table first, then any table of extra targets")
    p.add_argument("--paf", default="-", help="PAF grouped by query [stdin]")
    p.add_argument("-o", "--out", required=True, help="pair table (.gz to compress)")
    p.add_argument("--queries-out", required=True, help="per-query hit counts")
    p.add_argument("--chunk", type=int, help="query chunk in the PAF, so queries without hits get a row too")
    p.add_argument("--locus-dist", type=int, default=20000, help="pairs closer than this are one locus [%(default)s]")
    p.add_argument("--ltr-cov", type=float, default=0.5, help="LTR share used for the per-query counts [%(default)s]")
    p.add_argument("--min-x", type=float, default=0.3, help="internal share used for the per-query counts [%(default)s]")
    p.set_defaults(func=cmd_pairs)

    p = sub.add_parser("eval", help="score the rule for each K, X and coverage mode")
    p.add_argument("--parts", required=True, help="parts.tsv from prep")
    p.add_argument("--pairs", required=True, nargs="+", help="pair table(s) or quoted glob(s)")
    p.add_argument("--qsum", required=True, nargs="+", help="per-query table(s) or glob(s); they say which queries ran")
    p.add_argument("--fate-tsv", required=True, help="fate.tsv of the run (strict references and why each was lost)")
    p.add_argument("--rm-out", required=True, help="RepeatMasker .out[.gz] to label the LTRs")
    p.add_argument("--out-dir", required=True, help="folder for the result tables")
    p.add_argument("--k", default="1,2,3,5", help="minimum supporting loci to test [%(default)s]")
    p.add_argument("--x", default="0.3,0.5,0.8", help="internal coverage shares to test [%(default)s]")
    p.add_argument("--cov-mode", default="shorter,both", help="internal coverage of the shorter internal, or of both [%(default)s]")
    p.add_argument("--ltr-cov", type=float, default=0.5, help="share of the shorter LTR that must align [%(default)s]")
    p.add_argument("--locus-dist", type=int, default=20000, help="supporters closer than this are one locus [%(default)s]")
    p.add_argument("--min-dv", type=float, default=0.0,
                   help="ignore supporters less diverged than this (minimap2 dv tag, 0-1); 0 = off [%(default)s]")
    p.add_argument("--min-spec", type=float, default=0.0,
                   help="minimum share of LTR-matching partners that also match the internal region; 0 = off [%(default)s]")
    p.add_argument("--max-near", type=int, default=-1,
                   help="maximum homologous non-overlapping candidates within --locus-dist; -1 = off [%(default)s]")
    p.add_argument("--veto-pairs", nargs="+", help="pair table(s) or glob(s) of the queries against non-LTR-order candidates")
    p.add_argument("--veto-parts", help="parts.tsv of those non-LTR-order candidates")
    p.add_argument("--max-veto-frac", type=float, default=0.2,
                   help="reject when a larger share of all partners is of a non-LTR order (needs --veto-pairs) [%(default)s]")
    p.add_argument("--min-ro", type=float, default=0.8, help="reciprocal overlap for a reference match [%(default)s]")
    p.set_defaults(func=cmd_eval)
    return ap


def main(argv=None):
    global VERBOSE
    a = build_parser().parse_args(argv)
    VERBOSE = a.verbose
    a.func(a)


if __name__ == "__main__":
    main()
