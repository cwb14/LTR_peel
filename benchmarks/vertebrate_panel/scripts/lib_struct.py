#!/usr/bin/env python3
"""Find direct repeats inside each consensus of a de novo repeat library (FASTA, gz ok).

A RepeatModeler consensus that holds a whole LTR element (LTR-internal-LTR) carries its two
LTRs as a direct repeat. For every consensus this reports up to 3 direct-repeat pairs
(k-mer seeds on one diagonal band), so that a single RepeatMasker hit spanning both copies
can be recognised as a full-length element.

Output TSV: family, class, cons_len, a_start, a_end, b_start, b_end, n_seeds, density
(1-based consensus coordinates; a = upstream copy, b = downstream copy).
"""
import argparse
import collections
import gzip
import sys

K = 11
MIN_REP = 80      # min repeat length (bp)
MAX_REP = 6000    # max repeat length (bp)
MIN_GAP = 200     # min sequence between the two copies (bp)
BAND = 12         # diagonal band half-width (indels between the two copies)
MIN_DENS = 0.25   # min share of k-mer positions in the repeat that are seeded


def read_fasta(path):
    opener = gzip.open if path.endswith('.gz') else open
    name, seq = None, []
    with opener(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                if name:
                    yield name, ''.join(seq).upper()
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, ''.join(seq).upper()


def low_complexity(kmer):
    return len(set(kmer)) <= 2


def direct_repeats(seq, max_pairs=3):
    L = len(seq)
    if L < 2 * MIN_REP + MIN_GAP:
        return []
    idx = collections.defaultdict(list)
    for i in range(L - K + 1):
        km = seq[i:i + K]
        if 'N' in km or low_complexity(km):
            continue
        idx[km].append(i)
    diag = collections.Counter()
    for km, pos in idx.items():
        if len(pos) < 2 or len(pos) > 20:
            continue
        for x in range(len(pos)):
            for y in range(x + 1, len(pos)):
                d = pos[y] - pos[x]
                if d >= MIN_REP + MIN_GAP:
                    diag[d] += 1
    out, used = [], []
    for d, _ in diag.most_common(40):
        if any(abs(d - u) <= 2 * BAND for u in used):
            continue
        ipos = []
        for km, pos in idx.items():
            if len(pos) < 2 or len(pos) > 20:
                continue
            ps = set(pos)
            for i in pos:
                if any((i + d + o) in ps for o in range(-BAND, BAND + 1)):
                    ipos.append(i)
        if len(ipos) < 5:
            continue
        ipos.sort()
        # longest run of seeds without a gap > 150 bp
        best, cur = [], [ipos[0]]
        for p in ipos[1:]:
            if p - cur[-1] <= 150:
                cur.append(p)
            else:
                if len(cur) > len(best):
                    best = cur
                cur = [p]
        if len(cur) > len(best):
            best = cur
        a_s, a_e = best[0], best[-1] + K - 1
        rep = a_e - a_s + 1
        if rep < MIN_REP or rep > MAX_REP or d < rep + MIN_GAP:
            continue
        dens = len(set(best)) / max(1, rep - K + 1)
        if dens < MIN_DENS:
            continue
        out.append((a_s + 1, a_e + 1, a_s + d + 1, min(L, a_e + d + 1), len(best), dens))
        used.append(d)
        if len(out) >= max_pairs:
            break
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('fasta', help='library FASTA (RepeatModeler families), gz ok')
    ap.add_argument('-o', '--out', required=True, help='output TSV')
    ap.add_argument('-v', '--verbose', action='store_true', help='print per-class counts')
    a = ap.parse_args()
    n = nrep = 0
    cls_n = collections.Counter()
    with open(a.out, 'w') as fo:
        fo.write('family\tclass\tcons_len\ta_start\ta_end\tb_start\tb_end\tn_seeds\tdensity\n')
        for name, seq in read_fasta(a.fasta):
            fam, _, cls = name.partition('#')
            n += 1
            reps = direct_repeats(seq)
            if reps:
                nrep += 1
                cls_n[cls.split('/')[0]] += 1
            for r in reps:
                fo.write(f'{fam}\t{cls}\t{len(seq)}\t{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]:.2f}\n')
    print(f'{a.fasta}: {n} consensi, {nrep} with a direct repeat', file=sys.stderr)
    if a.verbose:
        print(dict(cls_n), file=sys.stderr)


if __name__ == '__main__':
    main()
