#!/usr/bin/env python3
"""Score candidate false-call filters on finished LTR_peel runs, without rerunning LTR_peel.

Two stages:

  bench.py annotate  one table row per LTR_peel call: its evidence columns, what two annotations
                     LTR_peel never used say about it (EDTA class of the two LTRs, share of the
                     call inside TRF tandem arrays), and the new measurements under test (k-mer
                     tandem scores inside the call, primer binding site).
  bench.py score     read those tables and write the result tables of README.md.

Everything is streamed; no genome is loaded. See README.md for the reference definitions.
"""
import argparse
import bisect
import glob
import gzip
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
from ltr_peel.flag_fp import _kmers_found  # noqa: E402  (LTR_peel's own tandem k-mer score)

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
PBS_SEED = 12            # contiguous bases that must match a tRNA 3' end
PBS_SHIFTS = range(0, 11)  # window starts 2 bp inside the LTR, so the PBS may start -2..+8 bp from its end
DECOY_SHIFT = 100        # the same search this far into the internal region is the chance control
MIN_TR_PERIOD = 50       # TRF arrays with a shorter unit are ignored
KS = (11, 15)
COLS = ["acc", "name", "chrom", "start", "end", "length", "ltr5_len", "ltr3_len", "internal_len",
        "depth", "strand", "order", "superfamily", "family", "family_size", "identity", "k2p",
        "confidence", "tsd", "tsd_offset", "motif", "n_domains", "core", "tier", "edta", "tr_frac",
        "fint11", "fltr11", "fint15", "fltr15", "pbs_len", "pbs_trna", "decoy_len", "wrong_len"]


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    """Yield (header, sequence) from a multi-line FASTA, one record in memory at a time."""
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].strip(), []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


# ---------------------------------------------------------------- primer binding site

def load_pbs(fastas, seed=PBS_SEED):
    """tRNA gene FASTAs -> {seed-mer: (tRNA type, full 18-mer PBS, offset in it)}.

    The PBS is the reverse complement of the last 18 bases of the mature tRNA, which is the gene's
    last 15 bases plus the CCA added after transcription. Seeds start 0-2 bases into the PBS.
    """
    seeds = {}
    for fa in fastas:
        for head, seq in read_fasta(fa):
            seq = seq.upper().replace("U", "T")
            name = head.split()[0].split("tRNA-")[-1]
            if "Und" in name or "Sup" in name or len(seq) < 60 or set(seq) - set("ACGT"):
                continue
            pbs = revcomp(seq[-15:] + "CCA")
            aa = "-".join(name.split("-")[:2])
            for t in range(0, 3):
                seeds.setdefault(pbs[t:t + seed], (aa, pbs, t))
    return seeds


def pbs_match(window, seeds, seed=PBS_SEED):
    """Longest run of bases matching a tRNA 3' end that starts in `window`; (0, '.') if none."""
    best, who = 0, "."
    if set(window) - set("ACGT"):
        return -1, "."          # masked or ambiguous: not testable
    for o in PBS_SHIFTS:
        hit = seeds.get(window[o:o + seed])
        if hit is None:
            continue
        aa, pbs, t = hit
        n = seed
        while t + n < len(pbs) and o + n < len(window) and window[o + n] == pbs[t + n]:
            n += 1
        if n > best:
            best, who = n, aa
    return best, who


def pbs_windows(seq, e5, s3, shift=0):
    """30-base windows where a PBS would start, read 5'->3' of the element, for each strand.

    e5 is the 0-based index of the first internal base, s3 that of the first base of the right
    LTR. `shift` moves both windows that far into the internal region (the decoy).
    """
    plus = seq[e5 - 2 + shift:e5 + 28 + shift]
    minus = revcomp(seq[s3 - 28 - shift:s3 + 2 - shift])
    return (plus if len(plus) == 30 else "N"), (minus if len(minus) == 30 else "N")


def pbs_call(seq, e5, s3, strand, seeds):
    """(pbs_len, tRNA, decoy_len, wrong_len) for one element. -1 means not testable.

    With a known strand only that end is searched and the other end is the wrong-strand control.
    With no strand both ends are searched, and so are both decoys.
    """
    real = pbs_windows(seq, e5, s3)
    decoy = pbs_windows(seq, e5, s3, DECOY_SHIFT) if s3 - e5 >= 2 * (DECOY_SHIFT + 30) else ("N", "N")
    r = [pbs_match(w, seeds) for w in real]
    d = [pbs_match(w, seeds)[0] for w in decoy]
    if strand == "+":
        return r[0][0], r[0][1], d[0], r[1][0]
    if strand == "-":
        return r[1][0], r[1][1], d[1], r[0][0]
    best = max(r, key=lambda x: x[0])
    return best[0], best[1], max(d), -1


# ---------------------------------------------------------------- tandem scores inside the call

def tandem_scores(ltr5, ltr3, internal, k):
    """(f_int, f_ltr): LTR_peel's k-mer score turned inwards.

    f_int: share of the internal region's k-mers that occur in the LTRs. A real element's internal
    region is unrelated to its LTRs; in a tandem array it is more copies of the same unit.
    f_ltr: share of one half of the 5' LTR's k-mers found in the other half (the larger of the two
    directions), which is high when the "LTR" is itself several units of an array.
    -1 where there are too few k-mers to judge.
    """
    f_int = _kmers_found(internal, ltr5 + "N" + ltr3, k) if len(internal) >= 4 * k else -1.0
    h = len(ltr5) // 2
    a, b = ltr5[:h], ltr5[h:]
    f_ltr = max(_kmers_found(a, b, k), _kmers_found(b, a, k)) if h >= 4 * k else -1.0
    return f_int, f_ltr


# ---------------------------------------------------------------- reference annotations

class Index:
    """Intervals with a payload per chromosome, queried by overlap."""

    def __init__(self):
        self.d = defaultdict(list)
        self.starts, self.maxlen = {}, {}

    def add(self, chrom, start, end, payload):
        self.d[chrom].append((start, end, payload))

    def freeze(self):
        for c, L in self.d.items():
            L.sort()
            self.starts[c] = [x[0] for x in L]
            self.maxlen[c] = max(e - s for s, e, _ in L) + 1

    def hits(self, chrom, start, end):
        L = self.d.get(chrom)
        if not L:
            return
        i = bisect.bisect_left(self.starts[chrom], start - self.maxlen[chrom])
        while i < len(L) and L[i][0] <= end:
            if L[i][1] >= start:
                yield L[i]
            i += 1


def edta_class(c):
    if c.startswith("LTR"):
        return "LTR"
    if c.startswith(("LINE", "SINE")):
        return "LINE/SINE"
    if c == "DNA/Helitron":
        return "Helitron"
    if c.startswith(("DNA", "MITE", "TIR")):
        return "TIR/MITE"
    return "other"


def union_bp(ivs):
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(ivs):
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s + 1
    return total


# ---------------------------------------------------------------- annotate

def annotate_genome(acc, run_dir, ref_dir, seeds, verbose=False):
    """Rows (dicts keyed by COLS) for every call of one finished run."""
    els = {}
    for tsv in sorted(glob.glob(os.path.join(run_dir, "*_depth*_clean_ltr.tsv"))):
        depth = int(os.path.basename(tsv).rsplit("_depth", 1)[1].split("_")[0])
        with open(tsv) as fh:
            head = fh.readline().lstrip("#").rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(head, line.rstrip("\n").split("\t")))
                name, cls = r["seq_id"].split("#")
                chrom, span = name.rsplit(":", 1)
                start, end = (int(x) for x in span.split("-"))
                order, sf = (cls.split("/") + ["unknown"])[:2]
                doms = {x.split("|")[0] for x in r["domains"].split(";")} if r["domains"] != "." else set()
                els[name] = {
                    "acc": acc, "name": name, "chrom": chrom, "start": start, "end": end,
                    "length": end - start + 1, "ltr5_len": int(r["ltr5_len"]),
                    "ltr3_len": int(r["ltr3_len"]), "depth": depth, "strand": r["strand"],
                    "order": order, "superfamily": sf, "family": r["family"],
                    "identity": r["identity"], "k2p": r["k2p"], "confidence": r["confidence"],
                    "tsd": r["tsd"], "tsd_offset": r["tsd_offset"], "motif": r["motif"],
                    "n_domains": len(doms), "core": int({"RT", "INT"} <= doms),
                    "_flip": r["orientation"] == "-",
                    "_l5": (int(r["ltr5_start"]), int(r["ltr5_end"])),
                    "_l3": (int(r["ltr3_start"]), int(r["ltr3_end"])), "_bp": Counter(), "_tr": []}
    fam_n, fam_dom = Counter(), Counter()
    for e in els.values():
        fam_n[e["family"]] += 1
        fam_dom[e["family"]] += e["n_domains"] > 0
    for e in els.values():
        has_fam = e["family"] not in (".", "NA", "")
        e["family_size"] = fam_n[e["family"]] if has_fam else 1
        e["tier"] = "S1" if e["n_domains"] else ("S2" if has_fam and fam_dom[e["family"]] else "S3")

    # sequence measurements: tandem k-mer scores and the primer binding site
    for fa in sorted(glob.glob(os.path.join(run_dir, "*_depth*_clean_ltr.fa"))):
        for head, seq in read_fasta(fa):
            e = els.get(head.split("#")[0])
            if e is None:
                continue
            seq = seq.upper()
            (a5, b5), (a3, b3) = e["_l5"], e["_l3"]
            ltr5, ltr3, internal = seq[a5 - 1:b5], seq[a3 - 1:b3], seq[b5:a3 - 1]
            e["internal_len"] = sum(internal.count(c) for c in "ACGT")
            for k in KS:
                e[f"fint{k}"], e[f"fltr{k}"] = tandem_scores(ltr5, ltr3, internal, k)
            # a record with orientation "-" is stored reverse-complemented, so the strand to read
            # it on is "+" when the element's strand and the record's orientation agree
            rec_strand = e["strand"] if e["strand"] == "." else "+-"[(e["strand"] == "-") != e["_flip"]]
            e["pbs_len"], e["pbs_trna"], e["decoy_len"], e["wrong_len"] = pbs_call(
                seq, b5, a3 - 1, rec_strand, seeds)

    # what EDTA calls most of the two LTRs
    ltr_ix, span_ix = Index(), Index()
    for name, e in els.items():
        for a, b in (e["_l5"], e["_l3"]):      # record coordinates -> genome coordinates
            if e["_flip"]:
                ltr_ix.add(e["chrom"], e["end"] - b + 1, e["end"] - a + 1, name)
            else:
                ltr_ix.add(e["chrom"], e["start"] + a - 1, e["start"] + b - 1, name)
        span_ix.add(e["chrom"], e["start"], e["end"], name)
    ltr_ix.freeze()
    span_ix.freeze()
    edta = glob.glob(os.path.join(ref_dir, acc, "*.EDTA.TEanno.gff3"))[0]
    with open(edta) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] in ("repeat_region", "target_site_duplication"):
                continue
            s, e_, cls = int(f[3]), int(f[4]), None
            for hs, he, name in ltr_ix.hits(f[0], s, e_):
                if cls is None:
                    i = f[8].find("classification=")
                    j = f[8].find(";", i)
                    cls = edta_class(f[8][i + 15:j if j > 0 else None].strip())
                els[name]["_bp"][cls] += min(e_, he) - max(s, hs) + 1
    # share of the call inside tandem arrays (TRF, unit >= MIN_TR_PERIOD)
    with open(os.path.join(ref_dir, acc, "satellome", acc + ".trf")) as fh:
        for line in fh:
            f = line.split("\t", 10)
            try:
                s, e_, period = int(f[6]), int(f[7]), float(f[8])
            except (ValueError, IndexError):
                continue
            if period < MIN_TR_PERIOD:
                continue
            for hs, he, name in span_ix.hits(f[2].rsplit("_", 2)[0], s, e_):
                els[name]["_tr"].append((max(s, hs), min(e_, he)))
    for e in els.values():
        ltr_bp = e["ltr5_len"] + e["ltr3_len"]
        e["edta"] = "none"
        if e["_bp"]:
            cls, bp = e["_bp"].most_common(1)[0]
            if bp >= 0.5 * ltr_bp:
                e["edta"] = cls
        e["tr_frac"] = round(union_bp(e["_tr"]) / e["length"], 3)
    if verbose:
        print(f"  {acc}: {len(els)} calls, tiers {dict(Counter(e['tier'] for e in els.values()))}",
              file=sys.stderr)
    return list(els.values())


def cmd_annotate(args):
    seeds = load_pbs(args.trna)
    if not seeds:
        sys.exit("error: no tRNA 3' ends read from --trna")
    genomes = read_genomes(args.genomes)
    os.makedirs(os.path.join(args.out, "per_genome"), exist_ok=True)
    print(f"annotate: {len(genomes)} genomes, {len(seeds)} PBS seeds", file=sys.stderr)
    for acc in genomes:
        out = os.path.join(args.out, "per_genome", acc + ".tsv.gz")
        if os.path.exists(out):
            continue                                   # resumable: finished genomes are skipped
        run_dir = os.path.join(args.runs, acc)
        if not os.path.exists(os.path.join(run_dir, "LTR_PEEL_DONE")):
            sys.exit(f"error: {run_dir} is not a finished LTR_peel run")
        rows = annotate_genome(acc, run_dir, args.ref, seeds, args.verbose)
        with gzip.open(out + ".tmp", "wt") as fh:
            fh.write("\t".join(COLS) + "\n")
            for e in rows:
                fh.write("\t".join(str(e.get(c, "NA")) for c in COLS) + "\n")
        os.replace(out + ".tmp", out)
    print("annotate: done", file=sys.stderr)


def read_genomes(path):
    """genomes.tsv (accession, species, group) -> {accession: (species, group)}, order kept."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            out[f[0]] = (f[1], f[2])
    return out


# ---------------------------------------------------------------- score

def load_rows(out_dir, genomes):
    """Per-element rows with the marks and the reference sets every rule is scored on."""
    rows = []
    for acc, (species, group) in genomes.items():
        with gzip.open(os.path.join(out_dir, "per_genome", acc + ".tsv.gz"), "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(head, line.rstrip("\n").split("\t")))
                r["group"], r["species"] = group, species
                for c in ("identity", "k2p", "tr_frac", "fint11", "fltr11", "fint15", "fltr15"):
                    r[c] = float(r[c])
                for c in ("internal_len", "pbs_len", "decoy_len", "wrong_len", "n_domains", "core"):
                    r[c] = int(r[c])
                rows.append(r)
    fam_n, fam_dom = Counter(), Counter()
    for r in rows:
        fam_n[r["acc"], r["family"]] += 1
        fam_dom[r["acc"], r["family"]] += r["n_domains"] > 0
    for r in rows:
        key = (r["acc"], r["family"])
        r["fam_share"] = fam_dom[key] / fam_n[key] if r["family"] not in (".", "NA", "") else 0.0
        r["dom"] = r["n_domains"] > 0
        r["tandem_ref"] = r["tr_frac"] >= 0.5
        r["contra"] = r["tandem_ref"] or r["edta"] in ("LINE/SINE", "TIR/MITE", "Helitron")
        r["contra_strict"] = r["tandem_ref"] or r["edta"] == "LINE/SINE"
        r["eltr"] = r["edta"] == "LTR" and not r["tandem_ref"]
        r["tsd_any"] = r["tsd"] not in (".", "NA")
        r["tsd_ends"] = r["tsd_any"] and r["tsd_offset"] == "0,0"        # TSD at the called ends
        r["tsd_ends5"] = r["tsd_ends"] and len(r["tsd"]) >= 5
        r["tgca"] = r["motif"] == "tg...ca"
        r["pbs"] = r["pbs_len"] >= PBS_SEED
        r["marks"] = r["tsd_ends"] + r["tgca"] + r["pbs"]
        r["POSD"] = r["dom"] and r["order"] == "LTR"                    # own LTR-type domains
        r["NEG"] = not r["dom"] and r["contra"]                         # no domain, contradicted
        r["POSN"] = not r["dom"] and r["eltr"]                          # no domain, EDTA says LTR
        r["UNR"] = not r["dom"] and not r["contra"] and not r["eltr"]   # no domain, unresolved
    return rows


def is_tandem(r, k, t, min_internal=100):
    """The tandem rule under test: no room for an internal region, an internal region made of
    the LTR's own sequence, or (only without a protein domain) an LTR made of repeated units."""
    return (r["internal_len"] < min_internal or r[f"fint{k}"] >= t
            or (r[f"fltr{k}"] >= t and not r["dom"]))


def share(rows, num, den, min_den=20):
    """[pooled %, median, min, max over genomes with >= min_den, n] of num among den."""
    by = defaultdict(lambda: [0, 0])
    for r in rows:
        if den(r):
            by[r["acc"]][1] += 1
            by[r["acc"]][0] += bool(num(r))
    n = sum(v[0] for v in by.values())
    d = sum(v[1] for v in by.values())
    per = sorted(100 * v[0] / v[1] for v in by.values() if v[1] >= min_den)
    if not d:
        return ["NA", "NA", "NA", "NA", 0]
    if not per:
        return [f"{100 * n / d:.1f}", "NA", "NA", "NA", d]
    return [f"{100 * n / d:.1f}", f"{per[len(per) // 2]:.1f}", f"{per[0]:.1f}", f"{per[-1]:.1f}", d]


def write_table(path, header, body):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in body:
            fh.write("\t".join(str(x) for x in row) + "\n")


def stat_cols(names):
    return [f"{n}_{s}" for n in names for s in ("pooled", "median", "min", "max", "n")]


def pct(rows, f):
    return f"{100 * sum(1 for r in rows if f(r)) / len(rows):.1f}" if rows else "NA"


def cmd_score(args):
    genomes = read_genomes(args.genomes)
    rows = load_rows(args.out, genomes)
    res = args.results
    os.makedirs(res, exist_ok=True)
    k, t = args.k, args.t

    def tand(r):
        return is_tandem(r, k, t)

    # per genome
    body = []
    for acc, (species, group) in genomes.items():
        L = [r for r in rows if r["acc"] == acc]
        body.append([acc, species, group, len(L), sum(r["dom"] for r in L),
                     sum(not r["dom"] for r in L), sum(r["NEG"] for r in L),
                     sum(r["POSN"] for r in L), sum(r["UNR"] for r in L),
                     pct(L, lambda r: r["contra"]), pct(L, lambda r: r["contra_strict"])])
    write_table(os.path.join(res, "per_genome.tsv"),
                ["accession", "species", "group", "calls", "own_domain", "no_domain",
                 "no_domain_contradicted", "no_domain_edta_ltr", "no_domain_unresolved",
                 "contradicted_pct", "contradicted_strict_pct"], body)

    # test 1: kinds of support against today's confidence
    groups = [
        ("own domain: RT and INT", lambda r: r["core"]),
        ("own domain: 2 or more, not RT and INT", lambda r: r["n_domains"] >= 2 and not r["core"]),
        ("own domain: 1", lambda r: r["n_domains"] == 1),
        ("no domain, >=50% of family has one", lambda r: not r["dom"] and r["fam_share"] >= 0.5),
        ("no domain, 0-50% of family has one", lambda r: not r["dom"] and 0 < r["fam_share"] < 0.5),
        ("no domain, none in family", lambda r: not r["dom"] and r["fam_share"] == 0),
    ]
    for conf in ("high", "medium", "low"):
        groups.append((f"confidence={conf}", lambda r, c=conf: r["confidence"] == c))
    for conf in ("high", "medium", "low"):
        groups.append((f"own domain, confidence={conf}", lambda r, c=conf: r["dom"] and r["confidence"] == c))
    for conf in ("high", "medium", "low"):
        groups.append((f"no domain, confidence={conf}", lambda r, c=conf: not r["dom"] and r["confidence"] == c))
    body = [[name] + share(rows, lambda r: r["contra"], den) + share(rows, lambda r: r["contra_strict"], den)
            + share(rows, lambda r: r["eltr"], den) + share(rows, lambda r: r["tandem_ref"], den)
            + share(rows, lambda r: r["pbs"], den) for name, den in groups]
    write_table(os.path.join(res, "support_vs_confidence.tsv"),
                ["group"] + stat_cols(["contradicted", "contradicted_strict", "edta_ltr", "tandem", "pbs"]),
                body)

    # test 2: tandem test inside the call
    rules = [("internal<100", lambda r: r["internal_len"] < 100)]
    for kk in KS:
        for tt in (0.2, 0.3, 0.5):
            rules += [
                (f"k{kk} f_int>={tt}", lambda r, kk=kk, tt=tt: r[f"fint{kk}"] >= tt),
                (f"k{kk} f_ltr>={tt}", lambda r, kk=kk, tt=tt: r[f"fltr{kk}"] >= tt),
                (f"k{kk} t{tt} internal<100 or f_int or f_ltr",
                 lambda r, kk=kk, tt=tt: r["internal_len"] < 100 or r[f"fint{kk}"] >= tt or r[f"fltr{kk}"] >= tt),
                (f"k{kk} t{tt} rule (f_ltr only without a domain)",
                 lambda r, kk=kk, tt=tt: is_tandem(r, kk, tt)),
            ]
    body = [[name, sum(1 for r in rows if rule(r))]
            + share(rows, rule, lambda r: not r["dom"] and r["tandem_ref"])
            + share(rows, rule, lambda r: r["NEG"]) + share(rows, rule, lambda r: r["POSD"])
            + share(rows, rule, lambda r: r["pbs"])
            + share(rows, rule, lambda r: r["POSN"]) + share(rows, rule, lambda r: r["UNR"])
            for name, rule in rules]
    write_table(os.path.join(res, "tandem_grid.tsv"),
                ["flag_when", "flagged"]
                + stat_cols(["no_domain_trf_tandem", "NEG", "POSD", "pbs_bearing", "POSN", "UNR"]), body)

    # test 3: rules for calls without a domain, written as "remove when"
    rules = [
        ("identity<0.85", lambda r: r["identity"] < 0.85),
        ("no TSD", lambda r: not r["tsd_any"]),
        ("no TSD at the unshifted ends", lambda r: not r["tsd_ends"]),
        ("no TSD of >=5 bp at the unshifted ends", lambda r: not r["tsd_ends5"]),
        ("ends not TG..CA", lambda r: not r["tgca"]),
        ("not confidence=high", lambda r: r["confidence"] != "high"),
        ("no PBS", lambda r: not r["pbs"]),
        ("none of TSD at the ends, TG..CA, PBS", lambda r: r["marks"] < 1),
        ("fewer than 2 of TSD at the ends, TG..CA, PBS", lambda r: r["marks"] < 2),
        ("tandem", tand),
        ("tandem or identity<0.85", lambda r: tand(r) or r["identity"] < 0.85),
        ("tandem or identity<0.85 or no mark", lambda r: tand(r) or r["identity"] < 0.85 or r["marks"] < 1),
        ("tandem or identity<0.85 or <2 marks", lambda r: tand(r) or r["identity"] < 0.85 or r["marks"] < 2),
    ]
    body = []
    for name, rule in rules:
        kept = [r for r in rows if not r["dom"] and not rule(r)]
        body.append([name] + share(rows, rule, lambda r: r["NEG"]) + share(rows, rule, lambda r: r["POSN"])
                    + share(rows, rule, lambda r: r["UNR"])
                    + share(rows, rule, lambda r: not r["dom"] and r["pbs"])
                    + [len(kept), pct(kept, lambda r: r["contra"]), pct(kept, lambda r: r["eltr"])])
    write_table(os.path.join(res, "domainless_rules.tsv"),
                ["remove_when"] + stat_cols(["NEG_removed", "POSN_removed", "UNR_removed", "pbs_bearing_removed"])
                + ["kept", "kept_contradicted_pct", "kept_edta_ltr_pct"], body)

    # test 4: primer binding site, by animal group and reference set
    sets = [("POSD k2p<0.05", lambda r: r["POSD"] and r["k2p"] < 0.05),
            ("POSD k2p>=0.05", lambda r: r["POSD"] and r["k2p"] >= 0.05),
            ("POSN", lambda r: r["POSN"]), ("UNR", lambda r: r["UNR"]), ("NEG", lambda r: r["NEG"])]
    body, trnas = [], []
    for grp in ["all"] + sorted({g for _, g in genomes.values()}):
        G = [r for r in rows if grp in ("all", r["group"])]
        for name, sel in sets:
            L = [r for r in G if sel(r) and r["pbs_len"] >= 0]
            D = [r for r in L if r["decoy_len"] >= 0]
            W = [r for r in L if r["wrong_len"] >= 0]
            body.append([grp, name, len(L), pct(L, lambda r: r["pbs_len"] >= 12),
                         pct(L, lambda r: r["pbs_len"] >= 14), pct(L, lambda r: r["pbs_len"] >= 18),
                         len(D), pct(D, lambda r: r["decoy_len"] >= 12),
                         len(W), pct(W, lambda r: r["wrong_len"] >= 12)])
        top = Counter(r["pbs_trna"] for r in G if r["POSD"] and r["pbs"]).most_common(6)
        trnas.append([grp, ", ".join(f"{a} {n}" for a, n in top)])
    write_table(os.path.join(res, "pbs.tsv"),
                ["group", "set", "testable", "pbs12_pct", "pbs14_pct", "pbs18_pct", "decoy_testable",
                 "decoy12_pct", "wrong_strand_testable", "wrong_strand12_pct"], body)
    write_table(os.path.join(res, "pbs_trnas.tsv"), ["group", "tRNAs_in_domain_bearing_calls"], trnas)

    # test 5: non-LTR evidence already in hand
    body = []
    for order, n in Counter(r["order"] for r in rows).most_common():
        L = [r for r in rows if r["order"] == order]
        body.append([f"voted order={order}", n, pct(L, lambda r: r["contra"]), pct(L, lambda r: r["eltr"]),
                     pct(L, lambda r: r["pbs"])])
    for name, sel in (("own domain", lambda r: r["dom"]), ("no domain", lambda r: not r["dom"])):
        L = [r for r in rows if sel(r)]
        for lab in ("LINE/SINE", "TIR/MITE", "Helitron"):
            M = [r for r in L if r["edta"] == lab]
            body.append([f"{name}, EDTA calls the LTRs {lab}", len(M), f"{100 * len(M) / len(L):.1f}% of group",
                         "", pct(M, lambda r: r["pbs"])])
    write_table(os.path.join(res, "nonltr.tsv"),
                ["group", "calls", "contradicted_pct", "edta_ltr_pct", "pbs_pct"], body)

    # test 6: combined rules, as "keep when"
    def ok(r, need):       # a call without a domain passes with this many marks
        return r["dom"] or (r["identity"] >= 0.85 and r["marks"] >= need)

    combos = [
        ("all calls (today)", lambda r: True),
        ("A own domain only", lambda r: r["dom"]),
        ("A2 own domain or one in the family", lambda r: r["dom"] or r["fam_share"] > 0),
        ("B not tandem", lambda r: not tand(r)),
        ("C B, and no-domain calls need identity>=0.85", lambda r: not tand(r) and ok(r, 0)),
        ("D C, and no-domain calls need 1 mark", lambda r: not tand(r) and ok(r, 1)),
        ("D0 as D, but the PBS does not count as a mark",
         lambda r: not tand(r) and ok(r, 0) and (r["dom"] or r["tsd_ends"] or r["tgca"])),
        ("E C, and no-domain calls need 2 marks", lambda r: not tand(r) and ok(r, 2)),
        ("F D, and 1-domain calls need 1 mark too",
         lambda r: not tand(r) and ok(r, 1) and (r["n_domains"] != 1 or r["marks"] >= 1)),
    ]
    body, per = [], []
    for name, keep in combos:
        kept = [r for r in rows if keep(r)]
        body.append([name, len(kept), f"{100 * len(kept) / len(rows):.1f}"]
                    + share(rows, lambda r: r["contra"], keep)
                    + share(rows, lambda r, keep=keep: not keep(r), lambda r: r["NEG"])
                    + share(rows, lambda r, keep=keep: not keep(r), lambda r: r["POSD"])
                    + share(rows, lambda r, keep=keep: not keep(r), lambda r: r["pbs"])
                    + share(rows, lambda r, keep=keep: not keep(r), lambda r: r["POSN"])
                    + share(rows, lambda r, keep=keep: not keep(r), lambda r: r["UNR"]))
        for acc, (species, _) in genomes.items():
            L = [r for r in rows if r["acc"] == acc]
            K = [r for r in L if keep(r)]
            per.append([name, acc, species, len(L), len(K), pct(K, lambda r: r["contra"])])
    write_table(os.path.join(res, "combined.tsv"),
                ["keep_when", "kept", "kept_pct"]
                + stat_cols(["kept_contradicted", "NEG_removed", "POSD_removed", "pbs_bearing_removed",
                             "POSN_removed", "UNR_removed"]), body)
    write_table(os.path.join(res, "combined_per_genome.tsv"),
                ["keep_when", "accession", "species", "calls", "kept", "kept_contradicted_pct"], per)
    print(f"score: {len(rows)} calls in {len(genomes)} genomes, tables in {res}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("annotate", help="build one table row per call (resumable per genome)")
    a.add_argument("--genomes", required=True, help="TSV: accession, species, group")
    a.add_argument("--runs", required=True, help="directory of finished LTR_peel runs, one per accession")
    a.add_argument("--ref", required=True,
                   help="directory with <acc>/*.EDTA.TEanno.gff3 and <acc>/satellome/<acc>.trf")
    a.add_argument("--trna", required=True, nargs="+", help="tRNA gene FASTA(s) for the PBS search")
    a.add_argument("--out", required=True, help="output directory for the per-element tables")
    a.add_argument("-v", "--verbose", action="store_true", help="per-genome progress")
    a.set_defaults(func=cmd_annotate)
    b = sub.add_parser("score", help="write the result tables from the per-element tables")
    b.add_argument("--genomes", required=True, help="TSV: accession, species, group")
    b.add_argument("--out", required=True, help="directory the annotate stage wrote to")
    b.add_argument("--results", required=True, help="directory for the result tables")
    b.add_argument("--k", type=int, default=15, choices=KS, help="k-mer size of the tandem rule [15]")
    b.add_argument("--t", type=float, default=0.3, help="k-mer share that calls a tandem array [0.3]")
    b.set_defaults(func=cmd_score)
    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
