#!/usr/bin/env python3
"""Score an LTR_peel final GFF3 against a reference table of full-length LTR elements.

Recall (always). For each reference element, the LTR_peel calls on the same sequence:
  RO80    a call has reciprocal overlap >= 0.8 with it (overlap / longer of the two)
  cov50   a single call covers >= 50% of the reference element

Precision view (--rm-out). Each call's left LTR, right LTR and internal part get the
RepeatMasker broad class holding most of their bp ('none' if unannotated bp is larger):
  both_ltr      both LTRs are RepeatMasker LTR-class
  same_family   both LTRs have the same top family, of class LTR or Unknown
  int_ltr       the internal part is LTR-class
With --depth-tsv these are also split by whether the call has a protein domain.

Output: one row per (label, ref_set, rm_class or ALL, div_bin or ALL). The call columns
describe the whole run, so they repeat on every row; they are NA when not computed.

Example:
  score_refs.py --gff RUN/X_LTRs_all_depth_LTR_cleaned.gff3 --refs refs/X.ref_elements.tsv \\
      --label X.base --rm-out refs/X.repeatModeler.out.gz \\
      --depth-tsv 'RUN/X_LTRs_depth*_clean_ltr.tsv' -o X.base.scores.tsv
"""
import argparse
import bisect
import collections
import glob
import gzip
import sys

RO_MIN, COV_MIN = 0.8, 0.5
DIV_EDGES = (5, 10, 15, 20)
DIV_LABELS = ('0-5', '5-10', '10-15', '15-20', '20+')
REF_NEED = ('ref_set', 'seqid', 'start', 'end', 'rm_class', 'div_mean')
# reference flags (columns of the reference table) tried in this order for a miss with no call
FLAGS = (('flag_diverged', 'too_diverged'), ('flag_ltr_short', 'ltr_lt100bp'),
         ('flag_ltr_long', 'ltr_gt7kb'), ('flag_ltr_unequal', 'ltr_len_ratio_lt0.65'),
         ('flag_elem_long', 'ltr_distance_gt15kb'), ('flag_small_scaffold', 'small_scaffold'),
         ('flag_lowcomplex', 'low_complexity'))
OUT_COLS = ['label', 'ref_set', 'rm_class', 'div_bin', 'n_refs', 'n_ro80', 'ro80_pct', 'n_cov50',
            'cov50_pct']
CALL_GROUPS = ('', '_dom', '_nodom')
CALL_METRICS = ('n_calls', 'both_ltr_pct', 'same_family_pct', 'int_ltr_pct')
PER_REF_COLS = ['peel_ro', 'peel_ro80', 'peel_cov', 'peel_cov50', 'peel_id', 'peel_start', 'peel_end',
                'peel_start_off', 'peel_end_off', 'peel_ltrL_len', 'peel_ltrR_len', 'peel_conf',
                'peel_class', 'peel_identity', 'miss_reason', 'miss_detail']
PER_CALL_COLS = ['label', 'call_id', 'seqid', 'start', 'end', 'strand', 'confidence', 'peel_class',
                 'has_domain', 'ltrL_start', 'ltrL_end', 'ltrR_start', 'ltrR_end',
                 'ltrL_rm_broad', 'ltrL_rm_class', 'ltrL_rm_family', 'ltrL_rm_frac',
                 'ltrR_rm_broad', 'ltrR_rm_class', 'ltrR_rm_family', 'ltrR_rm_frac',
                 'int_rm_broad', 'int_rm_class', 'int_rm_family', 'int_rm_frac',
                 'rm_ltr_both', 'same_family_both']

Hit = collections.namedtuple('Hit', 'gs ge name cls')


def log(msg):
    print(f'[score_refs] {msg}', file=sys.stderr)


def die(msg):
    sys.exit(f'[score_refs] ERROR: {msg}')


def xopen(path):
    try:
        return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)
    except OSError as e:
        die(f'cannot open {path}: {e.strerror}')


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


def div_bin(v):
    for e, l in zip(DIV_EDGES, DIV_LABELS):
        if v < e:
            return l
    return DIV_LABELS[-1]


def merged(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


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


EMPTY = Index([])


def best_match(idx, s, e):
    """Best reciprocal overlap and its item, best coverage of [s, e], item with most overlap bp."""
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
    """RepeatMasker label of [s, e]: broad class with most bp ('none' if unannotated bp is larger)."""
    L = e - s + 1
    if L <= 0:
        return {'broad': 'NA', 'cls': 'NA', 'fam': 'NA', 'frac': 0.0}
    bb, cc, ff = collections.Counter(), collections.Counter(), collections.Counter()
    ivs = []
    for h in idx.overlapping(s, e):
        a, b = max(h.gs, s), min(h.ge, e)
        br = broad(h.cls)
        bb[br] += b - a + 1
        cc[(br, norm_class(h.cls))] += b - a + 1
        ff[(br, h.name)] += b - a + 1
        ivs.append((a, b))
    none = L - sum(b - a + 1 for a, b in merged(ivs))
    top = bb.most_common(1)[0][0] if bb else 'none'
    if not bb or bb[top] < none:
        return {'broad': 'none', 'cls': 'none', 'fam': 'none', 'frac': none / L}
    return {'broad': top, 'cls': max((v, k[1]) for k, v in cc.items() if k[0] == top)[1],
            'fam': max((v, k[1]) for k, v in ff.items() if k[0] == top)[1],
            'frac': min(1.0, bb[top] / L)}


def load_domains(tsv_glob):
    """Call name (seqid:start-end) -> domains string, from LTR_peel *_clean_ltr.tsv files."""
    paths = sorted(glob.glob(tsv_glob))
    if not paths:
        die(f'no files match --depth-tsv {tsv_glob}')
    dom = {}
    for p in paths:
        with xopen(p) as fh:
            hdr = None
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if line.startswith('#'):
                    hdr = [x.lstrip('#') for x in f]
                    if 'seq_id' not in hdr or 'domains' not in hdr:
                        die(f'{p}: header lacks seq_id or domains column')
                    continue
                if hdr is None or len(f) < len(hdr):
                    continue
                d = dict(zip(hdr, f))
                dom[d['seq_id'].split('#')[0]] = d['domains']
    return dom, len(paths)


def load_calls(gff, dom):
    """LTR_retrotransposon features and their two LTRs, grouped by sequence."""
    calls, kids = {}, collections.defaultdict(list)
    n_bad = n_dup = 0
    with xopen(gff) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] not in ('LTR_retrotransposon', 'long_terminal_repeat'):
                continue
            a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
            try:
                s, e = int(f[3]), int(f[4])
                if f[2] == 'LTR_retrotransposon':
                    n_dup += a['ID'] in calls
                    calls[a['ID']] = {'id': a['ID'], 'seqid': f[0], 'start': s, 'end': e, 'strand': f[6], 'a': a}
                else:
                    kids[a['Parent']].append((s, e))
            except (ValueError, KeyError):
                n_bad += 1
    if n_bad:
        log(f'warning: skipped {n_bad} malformed GFF3 records in {gff}')
    if n_dup:
        log(f'warning: {n_dup} LTR_retrotransposon IDs repeat in {gff}; the last record of each is kept')
    by_seq = collections.defaultdict(list)
    n_norow = 0
    for cid, c in calls.items():
        k = sorted(kids.get(cid, []))
        if len(k) >= 2:
            c['L'], c['R'] = k[0], k[-1]
        else:  # no LTR child features: fall back on the length attributes
            try:
                l5, l3 = int(c['a'].get('ltr5_len', 0)), int(c['a'].get('ltr3_len', 0))
            except ValueError:
                l5 = l3 = 0
            ll, lr = (l5, l3) if c['strand'] != '-' else (l3, l5)
            c['L'], c['R'] = (c['start'], c['start'] + ll - 1), (c['end'] - lr + 1, c['end'])
        c['dom'] = None
        if dom is not None:
            d = dom.get(c['a'].get('Name', ''))
            if d is None:
                n_norow += 1
            else:
                c['dom'] = d not in ('.', '')
        by_seq[c['seqid']].append(c)
    for cs in by_seq.values():
        cs.sort(key=lambda c: (c['start'], c['end']))
    return by_seq, len(calls), n_norow


def load_refs(path):
    refs, n_bad = [], 0
    with xopen(path) as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        miss = [c for c in REF_NEED if c not in hdr]
        if miss:
            die(f'{path}: reference table lacks column(s) {", ".join(miss)}')
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) != len(hdr):
                n_bad += 1
                continue
            row = dict(zip(hdr, f))
            try:
                refs.append({'row': row, 'raw': f, 'seqid': row['seqid'], 'start': int(row['start']),
                             'end': int(row['end']), 'ref_set': row['ref_set'], 'cls': row['rm_class'],
                             'bin': div_bin(float(row['div_mean']))})
            except ValueError:
                n_bad += 1
    if not refs:
        die(f'{path}: no reference elements read')
    if n_bad:
        log(f'warning: skipped {n_bad} malformed rows in {path}')
    return refs, hdr


def score_refs(refs, by_seq):
    """Attach the best-matching call to every reference element."""
    idx = {sid: Index([(c['start'], c['end'], c) for c in cs]) for sid, cs in by_seq.items()}
    for r in refs:
        r['ro'], it, r['cov'], most = best_match(idx.get(r['seqid'], EMPTY), r['start'], r['end'])
        r['most'] = most[2] if most else None
        r['call'] = it[2] if it else r['most']


def miss_reason(r, has_flags):
    """Why a reference element has no RO80 call: an overlapping call first, then reference flags."""
    if r['ro'] >= RO_MIN:
        return '', ''
    s, en, mc = r['start'], r['end'], r['most']
    if mc is None:
        if not has_flags:
            return 'no_overlapping_call', ''
        return next((nm for k, nm in FLAGS if r['row'].get(k) == '1'), 'unexplained'), ''
    L, clen = en - s + 1, mc['end'] - mc['start'] + 1
    ov = min(mc['end'], en) - max(mc['start'], s) + 1
    so, eo = mc['start'] - s, mc['end'] - en
    if ov / L >= 0.9 and clen > L:
        reason = 'inside_larger_call'
    elif ov / clen >= 0.9 and clen < L:
        reason = 'boundary:call_inside_ref'
    else:
        reason = 'boundary:shifted'
    ends = [n for n, o in (('left', so), ('right', eo)) if abs(o) > 100]
    return reason, f'call={mc["id"]};start_off={so};end_off={eo};ends_off={"+".join(ends) or "none"}'


def load_rm_hits(path, by_seq):
    """One pass over a RepeatMasker .out(.gz), keeping only hits that overlap a call."""
    spans = {}
    for sid, cs in by_seq.items():
        m = merged((c['start'], c['end']) for c in cs)
        spans[sid] = ([x[0] for x in m], [x[1] for x in m])
    hits, seen, last, sp, n = collections.defaultdict(list), set(), None, None, 0
    with xopen(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 15 or not f[0].isdigit():
                continue
            if f[4] != last:
                last = f[4]
                seen.add(last)
                sp = spans.get(last)
            n += 1
            if sp is None:
                continue
            try:  # same record filter as the reference builder: all numeric fields must parse
                gs, ge = int(f[5]), int(f[6])
                float(f[1])
                if f[8] == '+':
                    int(f[11]), int(f[12]), int(f[13].strip('()'))
                else:
                    int(f[11].strip('()')), int(f[12]), int(f[13])
            except ValueError:
                continue
            i = bisect.bisect_right(sp[0], ge) - 1
            if i >= 0 and sp[1][i] >= gs:
                hits[last].append(Hit(gs, ge, f[9], f[10]))
    if not n:
        die(f'{path}: no RepeatMasker records read')
    return hits, seen, n


def label_calls(by_seq, hits):
    for sid, cs in by_seq.items():
        idx = Index(hits.get(sid, []))
        for c in cs:
            lab = [label_interval(idx, *c['L']), label_interval(idx, *c['R']),
                   label_interval(idx, c['L'][1] + 1, c['R'][0] - 1)]
            ok = ('LTR', 'Unknown')
            c['lab'] = lab
            c['both'] = lab[0]['broad'] == 'LTR' and lab[1]['broad'] == 'LTR'
            c['same'] = lab[0]['fam'] == lab[1]['fam'] and lab[0]['broad'] in ok and lab[1]['broad'] in ok
            c['int'] = lab[2]['broad'] == 'LTR'


def pct(a, b):
    return f'{100 * a / b:.2f}' if b else 'NA'


def call_columns(by_seq, labelled, have_dom):
    """Run-level call counts and shares for all calls, calls with and without a domain."""
    calls = [c for cs in by_seq.values() for c in cs]
    out = {}
    for g, keep in zip(CALL_GROUPS, (None, True, False)):
        S = calls if keep is None else [c for c in calls if c['dom'] is keep]
        known = keep is None or have_dom
        out['n_calls' + g] = len(S) if known else 'NA'
        for m, k in (('both_ltr_pct', 'both'), ('same_family_pct', 'same'), ('int_ltr_pct', 'int')):
            out[m + g] = pct(sum(c[k] for c in S), len(S)) if known and labelled else 'NA'
    return out


def summary_rows(refs):
    agg = collections.defaultdict(lambda: [0, 0, 0])
    for r in refs:
        for cls in ('ALL', r['cls']):
            for b in ('ALL', r['bin']):
                a = agg[(r['ref_set'], cls, b)]
                a[0] += 1
                a[1] += r['ro'] >= RO_MIN
                a[2] += r['cov'] >= COV_MIN
    bins = ('ALL',) + DIV_LABELS
    order = sorted(agg, key=lambda k: (k[0] not in ('strict', 'loose'), k[0] != 'strict', k[0],
                                        k[1] != 'ALL', k[1], bins.index(k[2])))
    return [(k, agg[k]) for k in order]


def fmt(v):
    return f'{v:.4g}' if isinstance(v, float) else str(v)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--gff', required=True, help='LTR_peel final GFF3 (*_all_depth_LTR_cleaned.gff3; .gz ok)')
    ap.add_argument('--refs', required=True,
                    help='reference table (*.ref_elements.tsv) with columns ' + ', '.join(REF_NEED))
    ap.add_argument('--label', required=True, help='run label written in the first column')
    ap.add_argument('--rm-out', default='',
                    help='RepeatMasker .out(.gz) on the same sequence names; adds the precision view')
    ap.add_argument('--depth-tsv', default='',
                    help="quoted glob of the run's *_depth*_clean_ltr.tsv files; splits calls by protein domain")
    ap.add_argument('-o', '--out', default='-', help='summary TSV (default: stdout)')
    ap.add_argument('--per-ref-out', default='', help='also write one row per reference element with its best call')
    ap.add_argument('--per-call-out', default='',
                    help='also write one row per call with its RepeatMasker labels (needs --rm-out)')
    ap.add_argument('-v', '--verbose', action='store_true', help='per-step progress and sanity checks')
    a = ap.parse_args(argv)
    if a.per_call_out and not a.rm_out:
        die('--per-call-out needs --rm-out')

    dom, n_tsv = load_domains(a.depth_tsv) if a.depth_tsv else (None, 0)
    by_seq, n_calls, n_norow = load_calls(a.gff, dom)
    refs, ref_hdr = load_refs(a.refs)
    ref_seqs = {r['seqid'] for r in refs}
    log(f'{a.label}: {n_calls} calls on {len(by_seq)} sequences; {len(refs)} reference elements '
        f'on {len(ref_seqs)} sequences')
    if not n_calls:
        log(f'warning: no LTR_retrotransposon features in {a.gff}; every recall will be 0')
    elif not ref_seqs & set(by_seq):
        die('calls and reference elements share no sequence name (e.g. '
            f'{next(iter(by_seq))} vs {next(iter(ref_seqs))}); wrong file or naming scheme')
    if dom is not None and n_norow:
        log(f'warning: {n_norow} of {n_calls} calls have no row in the {n_tsv} --depth-tsv files; '
            'they count in neither domain group')
    if a.verbose:
        log(f'calls on sequences without reference elements: '
            f'{sum(len(cs) for s, cs in by_seq.items() if s not in ref_seqs)}')
        if dom is not None:
            log(f'domain table: {len(dom)} rows from {n_tsv} files')

    score_refs(refs, by_seq)
    if a.rm_out:
        hits, rm_seqs, n_rm = load_rm_hits(a.rm_out, by_seq)
        absent = [s for s in by_seq if s not in rm_seqs]
        if n_calls and len(absent) == len(by_seq):
            die(f'no call sequence name (e.g. {absent[0]}) occurs in {a.rm_out}; wrong file or naming scheme')
        if absent:
            log(f'warning: {len(absent)} call sequences ({sum(len(by_seq[s]) for s in absent)} calls) '
                f'are absent from {a.rm_out}; their calls are labelled none')
        if a.verbose:
            log(f'RepeatMasker: {n_rm} records, {sum(len(v) for v in hits.values())} overlap a call')
        label_calls(by_seq, hits)
    cc = call_columns(by_seq, bool(a.rm_out), dom is not None)
    call_cols = [m + g for g in CALL_GROUPS for m in CALL_METRICS]

    rows = summary_rows(refs)
    fo = sys.stdout if a.out == '-' else open(a.out, 'w')
    fo.write('\t'.join(OUT_COLS + call_cols) + '\n')
    for (ref_set, cls, b), (n, n_ro, n_cov) in rows:
        fo.write('\t'.join(map(str, [a.label, ref_set, cls, b, n, n_ro, pct(n_ro, n), n_cov, pct(n_cov, n)] +
                               [cc[k] for k in call_cols])) + '\n')
    if fo is not sys.stdout:
        fo.close()

    if a.per_ref_out:
        has_flags = all(k in ref_hdr for k, _ in FLAGS)
        with open(a.per_ref_out, 'w') as fh:
            fh.write('\t'.join(['label'] + ref_hdr + PER_REF_COLS) + '\n')
            for r in refs:
                c = r['call']
                reason, detail = miss_reason(r, has_flags)
                v = [r['ro'], int(r['ro'] >= RO_MIN), r['cov'], int(r['cov'] >= COV_MIN)]
                if c:
                    v += [c['id'], c['start'], c['end'], c['start'] - r['start'], c['end'] - r['end'],
                          c['L'][1] - c['L'][0] + 1, c['R'][1] - c['R'][0] + 1, c['a'].get('confidence', '.'),
                          c['a'].get('classification', '.'), c['a'].get('identity', '.')]
                else:
                    v += ['.'] * 10
                fh.write('\t'.join([a.label] + r['raw'] + [fmt(x) for x in v + [reason, detail]]) + '\n')
    if a.per_call_out:
        with open(a.per_call_out, 'w') as fh:
            fh.write('\t'.join(PER_CALL_COLS) + '\n')
            for sid in sorted(by_seq):
                for c in by_seq[sid]:
                    v = [a.label, c['id'], sid, c['start'], c['end'], c['strand'], c['a'].get('confidence', '.'),
                         c['a'].get('classification', '.'), 'NA' if c['dom'] is None else int(c['dom']),
                         c['L'][0], c['L'][1], c['R'][0], c['R'][1]]
                    for lab in c['lab']:
                        v += [lab['broad'], lab['cls'], lab['fam'], lab['frac']]
                    fh.write('\t'.join(fmt(x) for x in v + [int(c['both']), int(c['same'])]) + '\n')

    for ref_set in sorted({k[0] for k, _ in rows}, key=lambda s: s != 'strict'):
        n, n_ro, n_cov = dict(rows)[(ref_set, 'ALL', 'ALL')]
        log(f'{a.label}: {ref_set} n={n} RO80 {pct(n_ro, n)}% cov50 {pct(n_cov, n)}%')
    if a.rm_out:
        log(f'{a.label}: calls {cc["n_calls"]}, both LTRs LTR-class {cc["both_ltr_pct"]}%, '
            f'same family {cc["same_family_pct"]}%')
    return 0


if __name__ == '__main__':
    sys.exit(main())
