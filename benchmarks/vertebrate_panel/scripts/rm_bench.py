#!/usr/bin/env python3
"""Benchmark LTR_peel (and EDTA intact) LTR-RT calls against one RepeatMasker .out track.

Streams the .out.gz one sequence at a time (never reads a genome FASTA) and writes
  <prefix>.ref_elements.tsv   one row per RM-reconstructed reference element (strict + loose)
  <prefix>.peel_calls.tsv     one row per LTR_peel call with its RepeatMasker labels
  <prefix>.totals.tsv         genome-wide bp / copy totals and solo-LTR estimate

Reference rule, two modes (auto-detected from family names):
  named  curated library with internal-part names (-int, -I, _I). Strict element = LTR chain,
         >= MIN_INT_BP of internal hits (same strand; same class or same RM ID), LTR chain of
         the same or a compatible family on the same strand, LTR end to LTR start <= MAX_INNER.
  coord  de novo library (no LTR/internal names). Strict element = two chains of the SAME family
         and strand (class LTR/* or Unknown) that cover the same consensus interval S
         (the direct repeat), S at the outer edge of both chains, no other hit of that family
         within min(element length, 2 kb) outside the element and no third copy of S inside it (tandem-array
         guards; hits > 2x longer than their consensus span are ignored), and LTR-class annotation on one
         strand covering >= MIN_INT_BP and >= MIN_INT_FRAC of the span between the two S copies
         and built from >= MIN_INT_BP of distinct consensus positions (not one piece in tandem).
         The two S copies are first extended through adjacent LTR/Unknown hits that are repeated
         at both copies (an LTR split over several de novo families).
         With --lib-struct, a single chain covering both terminal direct repeats of a consensus
         that holds a whole element is also a strict element (rm_id_linked=1 marks these).
  loose  (both modes) same LTR-class family, same strand, both chains >= 80% of consensus,
         1-15 kb apart, not strict (named: < MIN_INT_BP internal; coord: fails the internal test).
A chain = RM fragments joined by RM ID + family + strand (abutting, or collinear on the consensus).
"""
import argparse
import bisect
import collections
import glob
import gzip
import re
import sys

INT_RE = re.compile(r'(-[Ii]nt|_[Ii]nt|-I|_I|-[Ii]nternal)$')
MIN_LTR = 50          # named mode: min LTR chain length (bp) to enter the reference
MIN_LTR_COORD = 100   # coord mode: min shared consensus interval (bp)
MAX_LTR_COORD = 3000  # coord mode: max LTR length (bp), before and after extension
MIN_INT_BP = 200      # min annotated internal bp for a strict element
MAX_INNER = 25000     # max distance between the two LTRs of a strict element (bp)
LOOSE_MIN, LOOSE_MAX = 1000, 15000
FULL_COV = 0.8        # "near full consensus length"
CHAIN_ABUT = 100      # fragments this close (same ID/family/strand) are always joined
CHAIN_MAXGAP = 10000  # max genomic gap to join collinear fragments
SLOP = 50             # consensus overlap tolerated between collinear fragments
EDGE_TOL = 50         # coord mode: S must start within this of the chain's outer edge
MIN_INT_FRAC = 0.5    # coord mode: dominant-strand LTR-class bp must cover this share of the inner span
FLANK_MIN, FLANK_MAX = 100, 2000  # coord mode: no other hit of the LTR family within
#                       min(element length, FLANK_MAX) outside the element (tandem-array guard)
ADJ = 30              # coord mode: hits this close are adjacent (repeat extension)

Hit = collections.namedtuple('Hit', 'gs ge strand name cls cmin cmax clen rid div')


def norm_class(c):
    return c.replace('?', '')


def broad(c):
    top = norm_class(c).split('/')[0]
    if top == 'LTR':
        return 'LTR'
    if top in ('LINE', 'PLE'):
        return 'LINE'
    if top in ('SINE', 'DNA', 'RC', 'Unknown'):
        return top
    if top in ('Satellite', 'Simple_repeat', 'Low_complexity'):
        return 'Satellite/Simple'
    return 'other'


def ltr_sub(c):
    c = norm_class(c)
    return c.split('/', 1)[1] if '/' in c else 'unknown'


def compat(n1, n2):
    """Same or closely related curated LTR names (shared prefix, <= 2 trailing chars differ)."""
    if n1 == n2:
        return True
    k = 0
    for x, y in zip(n1, n2):
        if x != y:
            break
        k += 1
    return k >= 4 and k >= max(len(n1), len(n2)) - 2


def iter_rm(path):
    """Yield (seqid, seq_len, [Hit]) per sequence from a RepeatMasker .out(.gz)."""
    opener = gzip.open if path.endswith('.gz') else open
    cur, rows, slen, seen = None, [], 0, set()
    with opener(path, 'rt') as fh:
        for line in fh:
            f = line.split()
            if len(f) < 15 or not f[0].isdigit():
                continue
            sid = f[4]
            if sid != cur:
                if cur is not None:
                    yield cur, slen, rows
                if sid in seen:
                    sys.exit(f'ERROR: {path}: sequence {sid} is not contiguous in the file')
                seen.add(sid)
                cur, rows = sid, []
                slen = int(f[6]) + int(f[7].strip('()'))
            try:
                if f[8] == '+':
                    cb, ce, left = int(f[11]), int(f[12]), int(f[13].strip('()'))
                else:
                    left, ce, cb = int(f[11].strip('()')), int(f[12]), int(f[13])
                rows.append(Hit(int(f[5]), int(f[6]), '+' if f[8] == '+' else '-', f[9], f[10],
                                min(cb, ce), max(cb, ce), max(cb, ce) + left, f[14], float(f[1])))
            except ValueError:
                continue  # one malformed record: skip
    if cur is not None:
        yield cur, slen, rows


class Index:
    """Sorted intervals with prefix-max ends for overlap queries. Items are tuples (start, end, ...)."""

    def __init__(self, items):
        self.items = sorted(items, key=lambda x: (x[0], x[1]))
        self.starts = [x[0] for x in self.items]
        self.pm, m = [], 0
        for x in self.items:
            m = max(m, x[1])
            self.pm.append(m)

    def overlapping(self, qs, qe):
        i = bisect.bisect_right(self.starts, qe) - 1
        out = []
        while i >= 0 and self.pm[i] >= qs:
            if self.items[i][1] >= qs:
                out.append(self.items[i])
            i -= 1
        return out


def union_bp(ivs):
    tot, ce = 0, None
    cs = None
    for s, e in sorted(ivs):
        if cs is None:
            cs, ce = s, e
        elif s <= ce + 1:
            ce = max(ce, e)
        else:
            tot += ce - cs + 1
            cs, ce = s, e
    if cs is not None:
        tot += ce - cs + 1
    return tot


def merged(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def inter_bp(a, b):
    """bp shared by two merged, sorted interval lists."""
    i = j = tot = 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s <= e:
            tot += e - s + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return tot


class Chain:
    __slots__ = ('name', 'cls', 'strand', 'rid', 'frags', 'gs', 'ge', 'cmin', 'cmax', 'clen',
                 'bp', 'divbp', 'idx', 'used')

    def __init__(self, h):
        self.name, self.cls, self.strand, self.rid = h.name, h.cls, h.strand, h.rid
        self.frags = [h]
        self.gs, self.ge, self.cmin, self.cmax, self.clen = h.gs, h.ge, h.cmin, h.cmax, h.clen
        self.bp = h.ge - h.gs + 1
        self.divbp = h.div * self.bp
        self.used = ''

    def add(self, h):
        self.frags.append(h)
        self.ge = max(self.ge, h.ge)
        self.cmin, self.cmax = min(self.cmin, h.cmin), max(self.cmax, h.cmax)
        b = h.ge - h.gs + 1
        self.bp += b
        self.divbp += h.div * b

    @property
    def div(self):
        return self.divbp / self.bp

    @property
    def cov(self):
        return (self.cmax - self.cmin + 1) / self.clen if self.clen > 0 else 0.0

    @property
    def glen(self):
        return self.ge - self.gs + 1


def build_chains(side_hits, int_hits):
    """Join fragments by (RM ID, family, strand). An internal hit with the same RM ID closes chains."""
    events = [(h.gs, 0, h) for h in side_hits] + [(h.gs, 1, h) for h in int_hits]
    events.sort(key=lambda x: (x[0], x[1]))
    open_, by_rid, chains = {}, collections.defaultdict(set), []
    for _, kind, h in events:
        if kind == 1:
            for key in by_rid.pop(h.rid, ()):
                open_.pop(key, None)
            continue
        key = (h.rid, h.name, h.strand)
        c = open_.get(key)
        ok = False
        if c is not None:
            gap = h.gs - c.ge
            lf = c.frags[-1]
            if gap <= CHAIN_ABUT:
                ok = True
            elif gap <= CHAIN_MAXGAP:
                if h.strand == '+':
                    ok = h.cmin >= lf.cmax - SLOP and h.cmax > lf.cmax
                else:
                    ok = h.cmax <= lf.cmin + SLOP and h.cmin < lf.cmin
        if ok:
            c.add(h)
        else:
            c = Chain(h)
            chains.append(c)
            open_[key] = c
            by_rid[h.rid].add(key)
    chains.sort(key=lambda c: (c.gs, c.ge))
    for i, c in enumerate(chains):
        c.idx = i
    return chains


def project(chain, smin, smax):
    """Genomic extent of consensus interval [smin, smax] within a chain (linear interpolation)."""
    lo = hi = None
    for h in chain.frags:
        a, b = max(h.cmin, smin), min(h.cmax, smax)
        if a > b:
            continue
        span, glen = h.cmax - h.cmin, h.ge - h.gs
        if span <= 0:
            g1, g2 = h.gs, h.ge
        else:
            fa, fb = (a - h.cmin) / span, (b - h.cmin) / span
            if chain.strand == '+':
                g1, g2 = h.gs + fa * glen, h.gs + fb * glen
            else:
                g1, g2 = h.ge - fb * glen, h.ge - fa * glen
        lo = g1 if lo is None else min(lo, g1)
        hi = g2 if hi is None else max(hi, g2)
    if lo is None:
        return None
    return int(round(lo)), int(round(hi))


def top_by_bp(hits, qs, qe, keyf):
    d = collections.Counter()
    for h in hits:
        ov = min(h[1], qe) - max(h[0], qs) + 1
        if ov > 0:
            d[keyf(h)] += ov
    return d


def proj_hit(h, smin, smax):
    """Genomic extent of consensus interval [smin, smax] within one hit."""
    a, b = max(h.cmin, smin), min(h.cmax, smax)
    span, glen = h.cmax - h.cmin, h.ge - h.gs
    if a > b or span <= 0:
        return h.gs, h.ge
    fa, fb = (a - h.cmin) / span, (b - h.cmin) / span
    if h.strand == '+':
        return int(round(h.gs + fa * glen)), int(round(h.gs + fb * glen))
    return int(round(h.ge - fb * glen)), int(round(h.ge - fa * glen))


def extend_repeat(L, R, fam_idx, own, right_ok, left_ok):
    """Grow the two repeat copies L, R (genomic intervals) through adjacent LTR/Unknown hits that
    are also repeated at both copies (an LTR split across several de novo families)."""
    L, R = list(L), list(R)
    for side in ('right', 'left'):
        if (side == 'right' and not right_ok) or (side == 'left' and not left_ok):
            continue
        for _ in range(6):
            pair = []
            for iv in (L, R):
                p = iv[1] + 1 if side == 'right' else iv[0] - 1
                cand = [h for h in fam_idx.overlapping(p - ADJ, p + ADJ) if id(h) not in own and
                        abs((h.gs if side == 'right' else h.ge) - p) <= ADJ]
                pair.append(max(cand, key=lambda h: h.ge - h.gs) if cand else None)
            h1, h2 = pair
            if h1 is None or h2 is None or h1 is h2 or h1.name != h2.name or h1.strand != h2.strand:
                break
            smin, smax = max(h1.cmin, h2.cmin), min(h1.cmax, h2.cmax)
            if smax - smin + 1 < 30:
                break
            # the shared part must touch the junction in both hits
            low_side = (side == 'right') == (h1.strand == '+')
            if low_side:
                if smin - h1.cmin > ADJ or smin - h2.cmin > ADJ:
                    break
            elif h1.cmax - smax > ADJ or h2.cmax - smax > ADJ:
                break
            g1, g2 = proj_hit(h1, smin, smax), proj_hit(h2, smin, smax)
            if side == 'right':
                L[1], R[1] = g1[1], g2[1]
            else:
                L[0], R[0] = g1[0], g2[0]
            own = own | {id(h1), id(h2)}

            def full(h, smin=smin, smax=smax):
                return (smax - smin + 1) >= (h.cmax - h.cmin + 1) - ADJ

            if not (full(h1) and full(h2)):
                break
    return tuple(L), tuple(R)


def inner_support(inn, lo, hi):
    """Dominant-strand LTR-class bp within [lo, hi] and the distinct consensus bp behind it."""
    sbp = collections.Counter()
    for h in inn:
        sbp[h.strand] += min(h.ge, hi) - max(h.gs, lo) + 1
    if not sbp:
        return 0, 0
    st = max(sbp, key=sbp.get)
    fam = collections.defaultdict(list)
    for h in inn:
        if h.strand == st:
            fam[h.name].append((h.cmin, h.cmax))
    return sbp[st], sum(union_bp(v) for v in fam.values())


def build_refs(hits, mode, struct=None):
    """Return (elements, chains, solo_info). hits: all RM Hits of one sequence."""
    ltr_hits = [h for h in hits if broad(h.cls) == 'LTR']
    ltr_idx = Index(ltr_hits)
    els = []
    if mode == 'named':
        int_hits = [h for h in ltr_hits if INT_RE.search(h.name)]
        side = [h for h in ltr_hits if not INT_RE.search(h.name)]
        chains = build_chains(side, int_hits)
        int_idx = Index(int_hits)
        strict, loose = [], []
        n = len(chains)
        for i in range(n):
            a = chains[i]
            if a.glen < MIN_LTR:
                continue
            for j in range(i + 1, n):
                b = chains[j]
                inner = b.gs - a.ge - 1
                if inner > MAX_INNER:
                    break
                if inner < 0 or b.strand != a.strand or b.glen < MIN_LTR:
                    continue
                same_cls = norm_class(a.cls) == norm_class(b.cls)
                if not ((same_cls and compat(a.name, b.name)) or a.rid == b.rid):
                    continue
                ints = [h for h in int_idx.overlapping(a.ge + 1, b.gs - 1)
                        if h.gs > a.ge - 30 and h.ge < b.gs + 30]
                good = [h for h in ints if h.strand == a.strand and
                        (norm_class(h.cls) == norm_class(a.cls) or h.rid in (a.rid, b.rid))]
                int_bp = sum(h.ge - h.gs + 1 for h in good)
                linked = any(h.rid in (a.rid, b.rid) for h in good)
                if int_bp >= MIN_INT_BP:
                    strict.append((0 if linked else 1, inner, i, j, int_bp, linked, good))
                elif (a.name == b.name and sum(h.ge - h.gs + 1 for h in ints) < MIN_INT_BP and
                      LOOSE_MIN <= inner <= LOOSE_MAX and a.cov >= FULL_COV and b.cov >= FULL_COV):
                    loose.append((0, inner, i, j, int_bp, False, []))
        for cands, label in ((strict, 'strict'), (loose, 'loose')):
            ul, ur = set(), set()
            for _, _inner, i, j, int_bp, linked, good in sorted(cands, key=lambda x: x[:4]):
                a, b = chains[i], chains[j]
                if i in ul or j in ur:
                    continue
                if label == 'loose' and (a.used or b.used):
                    continue
                ul.add(i)
                ur.add(j)
                a.used = a.used or label
                b.used = b.used or label
                ic = top_by_bp(good, a.ge + 1, b.gs - 1, lambda h: h.name)
                els.append({
                    'ref_set': label, 'start': a.gs, 'end': b.ge, 'strand': a.strand, 'rm_class': ltr_sub(a.cls),
                    'ltr_family': a.name if a.name == b.name else a.name + '|' + b.name,
                    'int_family': ic.most_common(1)[0][0] if ic else '.', 'rm_id_linked': int(linked),
                    'L': (a.gs, a.ge), 'R': (b.gs, b.ge), 'ltr_cons_len': a.clen,
                    'ltrL_cov': a.cov, 'ltrR_cov': b.cov, 'div_L': a.div, 'div_R': b.div, 'int_bp': int_bp})
        solo = [c for c in chains if not c.used and c.cov >= FULL_COV]
        solo_info = {'n_chain': len(chains), 'n_solo': len(solo), 'solo_bp': sum(c.glen for c in solo),
                     'n_frag_chain': sum(1 for c in chains if not c.used and c.cov < FULL_COV),
                     'fam_s': {}}
        return els, chains, solo_info, ltr_hits

    # coord mode
    # hits much longer than the consensus span they align to are tandem arrays: not LTR candidates
    side = [h for h in hits if broad(h.cls) in ('LTR', 'Unknown') and
            h.ge - h.gs + 1 <= 2 * (h.cmax - h.cmin + 1) + 100]
    chains = build_chains(side, [])
    fam_idx = Index([h for h in hits if broad(h.cls) in ('LTR', 'Unknown')])
    groups = collections.defaultdict(list)
    for c in chains:
        groups[(c.name, c.strand)].append(c)
    strict, loose = [], []
    for (name, _strand), cl in groups.items():
        n = len(cl)
        for x in range(n):
            a = cl[x]
            for y in range(x + 1, n):
                b = cl[y]
                if b.gs - a.gs > MAX_INNER + 2 * MAX_LTR_COORD + 10000:
                    break
                if b.gs <= a.ge:
                    continue
                smin, smax = max(a.cmin, b.cmin), min(a.cmax, b.cmax)
                S = smax - smin + 1
                if S < MIN_LTR_COORD or S > MAX_LTR_COORD:
                    continue
                if S < 0.8 * min(a.cmax - a.cmin + 1, b.cmax - b.cmin + 1):
                    continue
                aS, bS = project(a, smin, smax), project(b, smin, smax)
                if aS is None or bS is None:
                    continue
                if aS[0] - a.gs > EDGE_TOL or b.ge - bS[1] > EDGE_TOL or aS[1] >= bS[0]:
                    continue
                own = set(map(id, a.frags)) | set(map(id, b.frags))
                aS, bS = extend_repeat(aS, bS, fam_idx, own, abs(a.ge - aS[1]) <= ADJ,
                                       abs(b.gs - bS[0]) <= ADJ)
                if aS[1] >= bS[0] or max(aS[1] - aS[0], bS[1] - bS[0]) + 1 > MAX_LTR_COORD:
                    continue
                inner = bS[0] - aS[1] - 1
                if inner > MAX_INNER:
                    continue
                # tandem-array guard: no other hit of the same family just outside either end
                fg = min(max(FLANK_MIN, bS[1] - aS[0] + 1), FLANK_MAX)
                if any(h.name == name and id(h) not in own
                       for h in fam_idx.overlapping(aS[0] - fg, aS[0] - 1) +
                       fam_idx.overlapping(bS[1] + 1, bS[1] + fg)):
                    continue
                # no third copy of the repeat between the two (tandem array)
                if inner > 0 and any(h.name == name and id(h) not in own and
                                     min(h.cmax, smax) - max(h.cmin, smin) + 1 >= 0.5 * S
                                     for h in fam_idx.overlapping(aS[1] + 1, bS[0] - 1)):
                    continue
                inn = ltr_idx.overlapping(aS[1] + 1, bS[0] - 1) if inner > 0 else []
                int_bp, int_cons = inner_support(inn, aS[1] + 1, bS[0] - 1)
                is_ltr = broad(a.cls) == 'LTR'
                if int_bp >= MIN_INT_BP and int_cons >= MIN_INT_BP and int_bp >= MIN_INT_FRAC * inner:
                    strict.append((0, inner, a.idx, b.idx, int_bp, (smin, smax), aS, bS, inn))
                elif (is_ltr and LOOSE_MIN <= inner <= LOOSE_MAX and a.cov >= FULL_COV and
                      b.cov >= FULL_COV):
                    loose.append((0, inner, a.idx, b.idx, int_bp, (smin, smax), aS, bS, inn))
    # full route: one chain spanning a consensus that itself carries terminal direct repeats
    for c in chains:
        for (A, B) in (struct or {}).get(c.name, ()):
            ok = True
            for iv in (A, B):
                covd = union_bp([(max(h.cmin, iv[0]), min(h.cmax, iv[1])) for h in c.frags
                                 if min(h.cmax, iv[1]) >= max(h.cmin, iv[0])])
                if covd < FULL_COV * (iv[1] - iv[0] + 1):
                    ok = False
            pa, pb = project(c, *A), project(c, *B)
            if not ok or pa is None or pb is None:
                continue
            aS, bS = sorted((pa, pb))
            inner = bS[0] - aS[1] - 1
            if inner <= 0 or inner > MAX_INNER:
                continue
            own = set(map(id, c.frags))
            fg = min(max(FLANK_MIN, bS[1] - aS[0] + 1), FLANK_MAX)
            if any(h.name == c.name and id(h) not in own
                   for h in fam_idx.overlapping(aS[0] - fg, aS[0] - 1) +
                   fam_idx.overlapping(bS[1] + 1, bS[1] + fg)):
                continue
            inn = ltr_idx.overlapping(aS[1] + 1, bS[0] - 1)
            int_bp, int_cons = inner_support(inn, aS[1] + 1, bS[0] - 1)
            if int_bp >= MIN_INT_BP and int_cons >= MIN_INT_BP and int_bp >= MIN_INT_FRAC * inner:
                strict.append((-1, inner, c.idx, c.idx, int_bp, A, aS, bS, inn))
                break
    fam_s = collections.defaultdict(list)
    for cands, label in ((strict, 'strict'), (loose, 'loose')):
        ul, ur = set(), set()
        for route, _inner, i, j, int_bp, S, aS, bS, inn in sorted(cands, key=lambda x: x[:4]):
            a, b = chains[i], chains[j]
            if route == 0 and (i in ul or j in ur):
                continue
            if label == 'loose' and (a.used or b.used):
                continue
            ul.add(i)
            ur.add(j)
            a.used = a.used or label
            b.used = b.used or label
            cc = top_by_bp(inn, aS[1] + 1, bS[0] - 1, lambda h: ltr_sub(h.cls))
            if broad(a.cls) == 'LTR':
                cc[ltr_sub(a.cls)] += (aS[1] - aS[0] + 1) + (bS[1] - bS[0] + 1)
            known = [(v, k) for k, v in cc.items() if k != 'unknown']
            cls = max(known)[1] if known else 'unknown'
            if broad(a.cls) == 'LTR' and ltr_sub(a.cls) != 'unknown':
                cls = ltr_sub(a.cls)  # the LTR family's own class wins over nested inserts
            ic = top_by_bp(inn, aS[1] + 1, bS[0] - 1, lambda h: h.name)
            slen = S[1] - S[0] + 1
            fam_s[a.name].append(S)
            els.append({
                'ref_set': label, 'start': aS[0], 'end': bS[1], 'strand': a.strand, 'rm_class': cls,
                'ltr_family': a.name, 'int_family': ic.most_common(1)[0][0] if ic else '.',
                'rm_id_linked': int(route == -1), 'L': aS, 'R': bS, 'ltr_cons_len': slen,
                'ltrL_cov': min(1.0, (min(a.cmax, S[1]) - max(a.cmin, S[0]) + 1) / slen),
                'ltrR_cov': min(1.0, (min(b.cmax, S[1]) - max(b.cmin, S[0]) + 1) / slen),
                'div_L': a.div, 'div_R': b.div, 'int_bp': int_bp, 'ltr_fam_class': norm_class(a.cls)})
    solo_info = {'n_chain': len(chains), 'n_solo': 0, 'solo_bp': 0, 'n_frag_chain': 0, 'fam_s': fam_s}
    return els, chains, solo_info, ltr_hits


def dedupe(els):
    """Drop a strict element that reciprocally overlaps (>= 0.8) an earlier, kept one."""
    keep, starts = [], []  # kept elements, sorted by start
    maxlen = max((e['end'] - e['start'] + 1 for e in els), default=0)
    for e in sorted(els, key=lambda e: (e['ref_set'] != 'strict', -min(e['L'][1] - e['L'][0],
                                                                         e['R'][1] - e['R'][0]))):
        dup = False
        i = bisect.bisect_right(starts, e['end']) - 1
        while i >= 0 and starts[i] >= e['start'] - maxlen:
            k = keep[i]
            ov = min(k['end'], e['end']) - max(k['start'], e['start']) + 1
            if ov > 0 and ov / max(k['end'] - k['start'] + 1, e['end'] - e['start'] + 1) >= 0.8:
                dup = True
                break
            i -= 1
        if not dup:
            p = bisect.bisect_right(starts, e['start'])
            starts.insert(p, e['start'])
            keep.insert(p, e)
    return sorted(keep, key=lambda e: (e['start'], e['end']))


def parse_attrs(s):
    return dict(x.split('=', 1) for x in s.split(';') if '=' in x)


def load_peel(gff, tsv_glob):
    dom = {}
    for p in glob.glob(tsv_glob):
        with open(p) as fh:
            hdr = None
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if line.startswith('#'):
                    hdr = [x.lstrip('#') for x in f]
                    continue
                if hdr is None or len(f) < len(hdr):
                    continue
                d = dict(zip(hdr, f))
                dom[d['seq_id'].split('#')[0]] = d.get('domains', '.')
    calls, kids = {}, collections.defaultdict(list)
    with open(gff) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9:
                continue
            a = parse_attrs(f[8])
            if f[2] == 'LTR_retrotransposon':
                calls[a['ID']] = {'id': a['ID'], 'seqid': f[0], 'start': int(f[3]), 'end': int(f[4]),
                                  'strand': f[6], 'a': a}
            elif f[2] == 'long_terminal_repeat':
                kids[a['Parent']].append((int(f[3]), int(f[4])))
    by_seq = collections.defaultdict(list)
    n_nodom_key = 0
    for cid, c in calls.items():
        k = sorted(kids.get(cid, []))
        if len(k) >= 2:
            c['L'], c['R'] = k[0], k[-1]
        else:  # fall back on attribute lengths
            l5, l3 = int(c['a'].get('ltr5_len', 0)), int(c['a'].get('ltr3_len', 0))
            ll, lr = (l5, l3) if c['strand'] != '-' else (l3, l5)
            c['L'], c['R'] = (c['start'], c['start'] + ll - 1), (c['end'] - lr + 1, c['end'])
        name = c['a'].get('Name', '')
        if name not in dom:
            n_nodom_key += 1
        c['domains'] = dom.get(name, 'NA')
        by_seq[c['seqid']].append(c)
    return by_seq, len(calls), n_nodom_key


def load_edta(gff, idmap):
    amap = {}
    if idmap:
        with open(idmap) as fh:
            for line in fh:
                f = line.split()
                if len(f) >= 2:
                    amap[f[0]] = f[1]
    by_seq = collections.defaultdict(list)
    n = 0
    with open(gff) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or not f[2].endswith('LTR_retrotransposon'):
                continue
            a = parse_attrs(f[8])
            by_seq[amap.get(f[0], f[0])].append(
                (int(f[3]), int(f[4]), a.get('ID', '.'), a.get('classification', a.get('Classification', '.')),
                 a.get('ltr_identity', '.')))
            n += 1
    return by_seq, n


def best_match(idx, s, e):
    """Best reciprocal-overlap item, best ref-coverage, and the item with the most overlap bp."""
    best_ro, best_item, best_cov, most_ov, most_item = 0.0, None, 0.0, 0, None
    L = e - s + 1
    for it in idx.overlapping(s, e):
        ov = min(it[1], e) - max(it[0], s) + 1
        ro = ov / max(L, it[1] - it[0] + 1)
        if ro > best_ro:
            best_ro, best_item = ro, it
        best_cov = max(best_cov, ov / L)
        if ov > most_ov:
            most_ov, most_item = ov, it
    return best_ro, best_item, best_cov, most_item


def label_interval(idx, s, e):
    """RM label of an interval: broad class with most bp ('none' if uncovered bp is largest)."""
    L = e - s + 1
    if L <= 0:
        return {'broad': 'NA', 'cls': 'NA', 'fam': 'NA', 'frac': 0.0, 'ltr_cls': 'NA', 'ltr_bp': 0, 'top_annot': 'NA'}
    hs = idx.overlapping(s, e)
    bb, cc, ff, lc = (collections.Counter() for _ in range(4))
    ivs = []
    for h in hs:
        a, b = max(h.gs, s), min(h.ge, e)
        ov = b - a + 1
        br = broad(h.cls)
        bb[br] += ov
        cc[(br, norm_class(h.cls))] += ov
        ff[(br, h.name)] += ov
        if br == 'LTR':
            lc[ltr_sub(h.cls)] += ov
        ivs.append((a, b))
    none = L - union_bp(ivs)
    top_annot = bb.most_common(1)[0][0] if bb else 'none'
    top = top_annot if bb and bb[top_annot] >= none else 'none'
    if top == 'none':
        cls = fam = 'none'
        frac = none / L
    else:
        cls = max((v, k[1]) for k, v in cc.items() if k[0] == top)[1]
        fam = max((v, k[1]) for k, v in ff.items() if k[0] == top)[1]
        frac = min(1.0, bb[top] / L)
    known = [(v, k) for k, v in lc.items() if k != 'unknown']
    ltr_cls = max(known)[1] if known else ('unknown' if lc else 'NA')
    return {'broad': top, 'cls': cls, 'fam': fam, 'frac': frac, 'ltr_cls': ltr_cls, 'ltr_bp': sum(lc.values()),
            'top_annot': top_annot}


REF_COLS = ['acc', 'track', 'mode', 'ref_id', 'ref_set', 'seqid', 'start', 'end', 'strand', 'elem_len',
            'rm_class', 'ltr_family', 'int_family', 'rm_id_linked', 'ltrL_start', 'ltrL_end',
            'ltrR_start', 'ltrR_end', 'ltrL_len', 'ltrR_len', 'ltr_cons_len', 'ltrL_cov', 'ltrR_cov',
            'div_L', 'div_R', 'div_mean', 'int_bp', 'inner_len', 'seq_len', 'simple_frac_elem',
            'simple_frac_ltr', 'peel_ro', 'peel_ro80', 'peel_cov', 'peel_cov50', 'peel_id',
            'peel_start', 'peel_end', 'peel_start_off', 'peel_end_off', 'peel_ltrL_len',
            'peel_ltrR_len', 'peel_ltrL_diff', 'peel_ltrR_diff', 'peel_conf', 'peel_class',
            'peel_identity', 'edta_ro', 'edta_ro80', 'edta_cov', 'edta_cov50', 'edta_id',
            'flag_ltr_short', 'flag_ltr_long', 'flag_ltr_unequal', 'flag_elem_long', 'flag_diverged',
            'flag_lowcomplex', 'flag_small_scaffold', 'miss_reason', 'miss_detail']
CALL_COLS = ['acc', 'track', 'call_id', 'seqid', 'start', 'end', 'strand', 'elem_len', 'depth',
             'peel_class', 'superfamily', 'clade', 'confidence', 'identity', 'ltr5_len', 'ltr3_len',
             'motif', 'tsd', 'family', 'family_size', 'has_domain', 'domains',
             'ltrL_rm_broad', 'ltrL_rm_class', 'ltrL_rm_family', 'ltrL_rm_frac',
             'ltrR_rm_broad', 'ltrR_rm_class', 'ltrR_rm_family', 'ltrR_rm_frac',
             'int_len', 'int_rm_broad', 'int_rm_class', 'int_rm_family', 'int_rm_frac',
             'int_rm_top_annot', 'int_rm_ltr_class', 'int_rm_ltr_bp', 'rm_ltr_both', 'rm_ltr_any',
             'same_family_both', 'ref_strict_ro80', 'ref_any_ro80', 'ref_class', 'edta_ro80', 'seq_len']


def fmt(v):
    if isinstance(v, float):
        return f'{v:.4g}'
    return str(v)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--acc', required=True, help='assembly accession (label)')
    ap.add_argument('--track', required=True, help='track label, e.g. rmsk or rmod')
    ap.add_argument('--rm-out', required=True, help='RepeatMasker .out or .out.gz')
    ap.add_argument('--peel-gff', required=True, help='LTR_peel GFF3')
    ap.add_argument('--peel-tsv', required=True, help='glob of LTR_peel clean_ltr.tsv files (domains)')
    ap.add_argument('--edta-gff', default='', help='EDTA intact GFF3 (optional)')
    ap.add_argument('--edta-idmap', default='', help='two-column alias->seqid map for the EDTA GFF3')
    ap.add_argument('--mode', default='auto', choices=['auto', 'named', 'coord'],
                    help='reference rule (auto: named if internal-part family names are present)')
    ap.add_argument('--lib-struct', default='', help='lib_struct.py TSV of consensus direct repeats (coord mode)')
    ap.add_argument('--small-scaffold', type=int, default=100000, help='small-scaffold bound (bp)')
    ap.add_argument('--div-bound', type=float, default=15.0, help='"too diverged" bound (RM %% div)')
    ap.add_argument('--prefix', required=True, help='output prefix')
    ap.add_argument('-v', '--verbose', action='store_true', help='per-sequence progress')
    a = ap.parse_args()

    peel, n_calls, n_nokey = load_peel(a.peel_gff, a.peel_tsv)
    edta, n_edta = load_edta(a.edta_gff, a.edta_idmap) if a.edta_gff else ({}, 0)
    print(f'[{a.acc} {a.track}] LTR_peel calls {n_calls} (no domain row: {n_nokey}); EDTA LTR {n_edta}',
          file=sys.stderr)

    struct = collections.defaultdict(list)
    if a.lib_struct:
        with open(a.lib_struct) as fh:
            next(fh)
            for line in fh:
                f = line.rstrip('\n').split('\t')
                L, a1, a2, b1, b2 = (int(x) for x in f[2:7])
                if f[1].startswith('LTR') and a1 <= 50 and L - b2 <= 50:  # terminal repeats only
                    struct[f[0]].append(((a1, a2), (b1, b2)))
    mode = a.mode
    if mode == 'auto':
        n_ltr = n_int = 0
        for _sid, _slen, hits in iter_rm(a.rm_out):
            for h in hits:
                if broad(h.cls) == 'LTR':
                    n_ltr += 1
                    n_int += bool(INT_RE.search(h.name))
            if n_ltr > 50000:
                break
        mode = 'named' if n_ltr and n_int / n_ltr > 0.01 else 'coord'
        print(f'[{a.acc} {a.track}] mode={mode} (LTR hits sampled {n_ltr}, internal-named {n_int})',
              file=sys.stderr)

    tot = collections.Counter()
    fam_s_all = collections.defaultdict(list)
    chains_keep = []  # coord mode: (name, cmin, cmax, glen, used) for the solo estimate
    rm_seqs = set()
    rid = 0
    with open(a.prefix + '.ref_elements.tsv', 'w') as fr, open(a.prefix + '.peel_calls.tsv', 'w') as fc:
        fr.write('\t'.join(REF_COLS) + '\n')
        fc.write('\t'.join(CALL_COLS) + '\n')

        def do_seq(sid, slen, hits):
            nonlocal rid
            rm_seqs.add(sid)
            hits.sort(key=lambda h: (h.gs, h.ge))
            idx = Index(hits)
            simp = Index([h for h in hits if broad(h.cls) == 'Satellite/Simple'])
            els, chains, solo, ltr_hits = build_refs(hits, mode, struct)
            els = dedupe(els)
            calls = peel.get(sid, [])
            cidx = Index([(c['start'], c['end'], c) for c in calls])
            eidx = Index(edta.get(sid, []))
            # totals
            ltr_m = merged([(h.gs, h.ge) for h in ltr_hits])
            call_m = merged([(c['start'], c['end']) for c in calls])
            edta_m = merged([(x[0], x[1]) for x in edta.get(sid, [])])
            ref_m = merged([(e['start'], e['end']) for e in els if e['ref_set'] == 'strict'])
            tot['seq_bp'] += slen
            tot['rm_ltr_hits'] += len(ltr_hits)
            tot['rm_ltr_ids'] += len({h.rid for h in ltr_hits})
            tot['rm_ltr_bp'] += sum(e - s + 1 for s, e in ltr_m)
            tot['peel_bp'] += sum(e - s + 1 for s, e in call_m)
            tot['edta_bp'] += sum(e - s + 1 for s, e in edta_m)
            tot['ref_strict_bp'] += sum(e - s + 1 for s, e in ref_m)
            tot['rm_ltr_bp_in_peel'] += inter_bp(ltr_m, call_m)
            tot['rm_ltr_bp_in_edta'] += inter_bp(ltr_m, edta_m)
            tot['rm_ltr_bp_in_ref_strict'] += inter_bp(ltr_m, ref_m)
            tot['chains'] += solo['n_chain']
            if mode == 'named':
                tot['solo_n'] += solo['n_solo']
                tot['solo_bp'] += solo['solo_bp']
                tot['ltr_fragment_chains'] += solo['n_frag_chain']
            else:
                for k, v in solo['fam_s'].items():
                    fam_s_all[k].extend(v)
                for c in chains:
                    if broad(c.cls) in ('LTR', 'Unknown'):
                        chains_keep.append((c.name, c.cmin, c.cmax, c.glen, c.used))
            # reference elements
            ref_idx_items = []
            for e in els:
                rid += 1
                s, en = e['start'], e['end']
                L = en - s + 1
                lL, lR = e['L'][1] - e['L'][0] + 1, e['R'][1] - e['R'][0] + 1
                inner = e['R'][0] - e['L'][1] - 1
                dm = (e['div_L'] * lL + e['div_R'] * lR) / (lL + lR)
                sf_e = union_bp([(max(h.gs, s), min(h.ge, en)) for h in simp.overlapping(s, en)]) / L
                sf_l = 0.0
                for (ls, le) in (e['L'], e['R']):
                    u = union_bp([(max(h.gs, ls), min(h.ge, le)) for h in simp.overlapping(ls, le)])
                    sf_l = max(sf_l, u / (le - ls + 1))
                ro, it, cov, most = best_match(cidx, s, en)
                c = (it or most)
                c = c[2] if c else None
                ero, eit, ecov, _ = best_match(eidx, s, en)
                fl = {
                    'flag_ltr_short': int(min(lL, lR) < 100), 'flag_ltr_long': int(max(lL, lR) > 7000),
                    'flag_ltr_unequal': int(min(lL, lR) / max(lL, lR) < 0.65),
                    'flag_elem_long': int(e['R'][0] - e['L'][0] > 15000),
                    'flag_diverged': int(dm >= a.div_bound),
                    'flag_lowcomplex': int(sf_l >= 0.5 or sf_e >= 0.3),
                    'flag_small_scaffold': int(slen < a.small_scaffold)}
                reason = detail = ''
                if ro < 0.8:
                    if most is not None:
                        mc = most[2]
                        ov = min(mc['end'], en) - max(mc['start'], s) + 1
                        so, eo = mc['start'] - s, mc['end'] - en
                        clen = mc['end'] - mc['start'] + 1
                        if ov / L >= 0.9 and clen > L:
                            reason = 'inside_larger_call'
                        elif ov / clen >= 0.9 and clen < L:
                            reason = 'boundary:call_inside_ref'
                        else:
                            reason = 'boundary:shifted'
                        ends = [n for n, o in (('left', so), ('right', eo)) if abs(o) > 100]
                        detail = f'call={mc["id"]};start_off={so};end_off={eo};ends_off={"+".join(ends) or "none"}'
                    else:
                        for k, nm in (('flag_diverged', 'too_diverged'),
                                      ('flag_ltr_short', 'ltr_lt100bp'), ('flag_ltr_long', 'ltr_gt7kb'),
                                      ('flag_ltr_unequal', 'ltr_len_ratio_lt0.65'),
                                      ('flag_elem_long', 'ltr_distance_gt15kb'),
                                      ('flag_small_scaffold', 'small_scaffold'),
                                      ('flag_lowcomplex', 'low_complexity')):
                            if fl[k]:
                                reason = nm
                                break
                        else:
                            reason = 'unexplained'
                row = dict(
                    acc=a.acc, track=a.track, mode=mode, ref_id=f'{a.acc}.{a.track}.R{rid:06d}',
                    ref_set=e['ref_set'], seqid=sid, start=s, end=en, strand=e['strand'], elem_len=L,
                    rm_class=e['rm_class'], ltr_family=e['ltr_family'], int_family=e['int_family'],
                    rm_id_linked=e['rm_id_linked'], ltrL_start=e['L'][0], ltrL_end=e['L'][1],
                    ltrR_start=e['R'][0], ltrR_end=e['R'][1], ltrL_len=lL, ltrR_len=lR,
                    ltr_cons_len=e['ltr_cons_len'], ltrL_cov=e['ltrL_cov'], ltrR_cov=e['ltrR_cov'],
                    div_L=e['div_L'], div_R=e['div_R'], div_mean=dm, int_bp=e['int_bp'],
                    inner_len=inner, seq_len=slen, simple_frac_elem=sf_e, simple_frac_ltr=sf_l,
                    peel_ro=ro, peel_ro80=int(ro >= 0.8), peel_cov=cov, peel_cov50=int(cov >= 0.5),
                    peel_id=c['id'] if c else '.', peel_start=c['start'] if c else '.',
                    peel_end=c['end'] if c else '.',
                    peel_start_off=c['start'] - s if c else '.', peel_end_off=c['end'] - en if c else '.',
                    peel_ltrL_len=c['L'][1] - c['L'][0] + 1 if c else '.',
                    peel_ltrR_len=c['R'][1] - c['R'][0] + 1 if c else '.',
                    peel_ltrL_diff=(c['L'][1] - c['L'][0] + 1) - lL if c else '.',
                    peel_ltrR_diff=(c['R'][1] - c['R'][0] + 1) - lR if c else '.',
                    peel_conf=c['a'].get('confidence', '.') if c else '.',
                    peel_class=c['a'].get('classification', '.') if c else '.',
                    peel_identity=c['a'].get('identity', '.') if c else '.',
                    edta_ro=ero, edta_ro80=int(ero >= 0.8), edta_cov=ecov, edta_cov50=int(ecov >= 0.5),
                    edta_id=eit[2] if eit else '.', miss_reason=reason, miss_detail=detail, **fl)
                fr.write('\t'.join(fmt(row[k]) for k in REF_COLS) + '\n')
                ref_idx_items.append((s, en, e['ref_set'], e['rm_class']))
            # calls
            ridx = Index(ref_idx_items)
            for c in sorted(calls, key=lambda c: (c['start'], c['end'])):
                at = c['a']
                lab = [label_interval(idx, *c['L']), label_interval(idx, *c['R']),
                       label_interval(idx, c['L'][1] + 1, c['R'][0] - 1)]
                both = int(lab[0]['broad'] == 'LTR' and lab[1]['broad'] == 'LTR')
                anyl = int(lab[0]['broad'] == 'LTR' or lab[1]['broad'] == 'LTR')
                same = int(lab[0]['fam'] == lab[1]['fam'] and lab[0]['broad'] in ('LTR', 'Unknown') and
                           lab[1]['broad'] in ('LTR', 'Unknown'))
                rs = ra = 0
                rcls = '.'
                L = c['end'] - c['start'] + 1
                for it in ridx.overlapping(c['start'], c['end']):
                    ov = min(it[1], c['end']) - max(it[0], c['start']) + 1
                    if ov / max(L, it[1] - it[0] + 1) >= 0.8:
                        ra = 1
                        rcls = it[3]
                        if it[2] == 'strict':
                            rs = 1
                ero = best_match(eidx, c['start'], c['end'])[0]
                d = c['domains']
                row = {
                    'acc': a.acc, 'track': a.track, 'call_id': c['id'], 'seqid': sid, 'start': c['start'], 'end': c['end'],
                    'strand': c['strand'], 'elem_len': L, 'depth': at.get('depth', '.'),
                    'peel_class': at.get('classification', '.'), 'superfamily': at.get('superfamily', '.'),
                    'clade': at.get('clade', '.'), 'confidence': at.get('confidence', '.'),
                    'identity': at.get('identity', '.'), 'ltr5_len': at.get('ltr5_len', '.'),
                    'ltr3_len': at.get('ltr3_len', '.'), 'motif': at.get('motif', '.'), 'tsd': at.get('tsd', '.'),
                    'family': at.get('family', '.'), 'family_size': at.get('family_size', '.'),
                    'has_domain': 'NA' if d == 'NA' else int(d not in ('.', '')), 'domains': d,
                    'ltrL_rm_broad': lab[0]['broad'], 'ltrL_rm_class': lab[0]['cls'], 'ltrL_rm_family': lab[0]['fam'],
                    'ltrL_rm_frac': lab[0]['frac'], 'ltrR_rm_broad': lab[1]['broad'], 'ltrR_rm_class': lab[1]['cls'],
                    'ltrR_rm_family': lab[1]['fam'], 'ltrR_rm_frac': lab[1]['frac'],
                    'int_len': max(0, c['R'][0] - c['L'][1] - 1), 'int_rm_broad': lab[2]['broad'],
                    'int_rm_class': lab[2]['cls'], 'int_rm_family': lab[2]['fam'], 'int_rm_frac': lab[2]['frac'],
                    'int_rm_top_annot': lab[2]['top_annot'], 'int_rm_ltr_class': lab[2]['ltr_cls'],
                    'int_rm_ltr_bp': lab[2]['ltr_bp'], 'rm_ltr_both': both, 'rm_ltr_any': anyl,
                    'same_family_both': same, 'ref_strict_ro80': rs, 'ref_any_ro80': ra, 'ref_class': rcls,
                    'edta_ro80': int(ero >= 0.8), 'seq_len': slen}
                fc.write('\t'.join(fmt(row[k]) for k in CALL_COLS) + '\n')
            if a.verbose:
                print(f'  {sid} hits={len(hits)} refs={len(els)} calls={len(calls)}', file=sys.stderr)

        for sid, slen, hits in iter_rm(a.rm_out):
            do_seq(sid, slen, hits)
        missing = [s for s in peel if s not in rm_seqs]
        for sid in missing:
            do_seq(sid, 0, [])
        tot['peel_seqids'] = len(peel)
        tot['peel_seqids_not_in_rm'] = len(missing)
        tot['edta_seqids_not_in_rm'] = sum(1 for s in edta if s not in rm_seqs)
        tot['peel_calls_on_missing_seqids'] = sum(len(peel[s]) for s in missing)

    if mode == 'coord':
        # solo estimate: chains of families validated as LTRs (>= 1 reference element), covering
        # >= 80% of that family's LTR consensus interval, not used in any reference element
        fam_iv = {}
        for k, v in fam_s_all.items():
            lo = sorted(x[0] for x in v)[len(v) // 2]
            hi = sorted(x[1] for x in v)[len(v) // 2]
            fam_iv[k] = (lo, hi)
        tot['validated_ltr_families'] = len(fam_iv)
        for name, cmin, cmax, _glen, used in chains_keep:
            if used or name not in fam_iv:
                continue
            lo, hi = fam_iv[name]
            ov = min(cmax, hi) - max(cmin, lo) + 1
            if ov >= FULL_COV * (hi - lo + 1):
                tot['solo_n'] += 1
                tot['solo_bp'] += ov
            elif ov > 0:
                tot['ltr_fragment_chains'] += 1
    with open(a.prefix + '.totals.tsv', 'w') as ft:
        ft.write('acc\ttrack\tmode\tkey\tvalue\n')
        for k in sorted(tot):
            ft.write(f'{a.acc}\t{a.track}\t{mode}\t{k}\t{tot[k]}\n')
    print(f'[{a.acc} {a.track}] done: {rid} reference elements', file=sys.stderr)


if __name__ == '__main__':
    main()
