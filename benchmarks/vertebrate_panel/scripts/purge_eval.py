#!/usr/bin/env python3
"""Evaluate LTR_peel's false-positive family check on one test run.

Reads the kept working tables of a one-attempt run (--fp-mask-threshold 1 --keep-intermediates), straight
from intermediates.tar.gz, and answers three questions without rerunning anything:

  1. Which families did the check judge (>= 10 members), what did it decide, and do the purged ones look
     like real LTR retrotransposons (own protein domains, matched by EDTA intact elements, RM2 label)?
  2. What is the recall of EDTA intact LTR elements under six scenarios, by set arithmetic on the calls:
       a  batch final GFF3 (hard-mask and re-detection where it triggered; needs --batch-gff)
       b  one attempt, flagged families and tandem-flagged calls removed (this run's final)
       c  one attempt, nothing removed (calls before the check)
       d  one attempt, first gate replaced: a family is safe when >= 51% of members carry an LTR-RT
          protein domain or a named (non-unknown) LTR superfamily; second gate and tandem test unchanged
       e  one attempt, no family removed, only tandem-flagged calls removed
       f  one attempt, family verdict replaced by a structural rule: a judged family is false only when
          both its share of members with a TSD is below --f-min-tsd and its share of members with their
          own LTR-RT protein domain is below --f-min-domain; every other family is kept, whatever the
          current check said; tandem-flagged calls removed as in (b)
  3. Would the 0.10 masking trigger fire: flagged elements / all elements, current gate versus (d), (f).

Outputs <out-prefix>.families.tsv, .scenarios.tsv, .fp_fraction.tsv and .edta_elements.tsv.gz.
Python 3 standard library only. The optional RM2-library mode needs makeblastdb and blastn on PATH.
"""
import argparse
import bisect
import gzip
import os
import re
import shutil
import statistics
import subprocess
import sys
import tarfile
import tempfile
from collections import Counter, defaultdict

BIN = 50000
TOL = 50                    # "exact": both ends within this many bp
MIN_TR_PERIOD = 50          # TRF arrays with a shorter unit are ignored
IGNORE = frozenset({"unknown", "mixture"})
LTR_DOMAINS = frozenset({"GAG", "PROT", "AP", "RT", "RH", "INT", "CHD", "CHDCR", "CH", "ARH"})
NON_LTR_DOMAIN_GROUPS = frozenset({"LINE", "Penelope", "DIRS", "pararetrovirus"})
ID_RE = re.compile(r"^(.+):(\d+)-(\d+)(?:#(.*))?$")
VERBOSE = False


def log(msg, always=False):
    if always or VERBOSE:
        print(msg, file=sys.stderr, flush=True)


def die(msg):
    sys.exit(f"[ERROR] {msg}")


# ----------------------------------------------------------------------------- reading run tables
WANTED = re.compile(r"(_depth\d+(_clean)?_ltr\.tsv|_all_ltr\.(consensus|internal)_id[\d.]+_cluster\.tsv|"
                    r"_fpcheck\.(family_scores|fp_families|tandem)\.tsv|_reboundary\.tsv)$")


class RunTables:
    """Working tables of one run: files in the run folder, and members of intermediates.tar.gz, which is
    read once, in memory, without unpacking (only the small tables named by WANTED)."""

    def __init__(self, run_dir, prefix):
        if not os.path.isdir(run_dir):
            die(f"no such run folder: {run_dir}")
        self.run_dir = run_dir
        self.in_dir = {n for n in os.listdir(run_dir) if n.startswith(prefix) and WANTED.search(n)}
        self.in_tar = {}
        tar_path = os.path.join(run_dir, "intermediates.tar.gz")
        if os.path.isfile(tar_path):
            try:
                with tarfile.open(tar_path) as t:
                    for m in t:
                        base = os.path.basename(m.name)
                        if m.isfile() and base.startswith(prefix) and WANTED.search(base) \
                                and base not in self.in_tar:
                            self.in_tar[base] = t.extractfile(m).read().decode().splitlines()
            except (tarfile.TarError, EOFError, OSError) as e:
                die(f"cannot read {tar_path}: {e}")

    def names(self):
        return self.in_dir | set(self.in_tar)

    def has(self, name):
        return name in self.in_dir or name in self.in_tar

    def find(self, pattern):
        """The one table whose name matches the regex, or None."""
        hits = sorted(n for n in self.names() if re.search(pattern, n))
        return hits[0] if hits else None

    def lines(self, name, prefer_tar=False):
        if name in self.in_tar and (prefer_tar or name not in self.in_dir):
            return self.in_tar[name]
        if name in self.in_dir:
            with open(os.path.join(self.run_dir, name)) as fh:
                return fh.read().splitlines()
        die(f"table {name} is neither in {self.run_dir} nor in its intermediates.tar.gz")


def coord_of(element_id):
    return element_id.split("#", 1)[0]


def parse_label(element_id):
    """'chrom:start-end#Class/Super/Clade' -> (class, superfamily, clade); missing tokens are 'unknown'."""
    tag = element_id.split("#", 1)[1] if "#" in element_id else ""
    bits = tag.split("/")
    return tuple(bits[i] if len(bits) > i and bits[i] else "unknown" for i in range(3))


def has_ltr_domain(domains):
    """True when the domains field ('RT|Retrovirus@1-2;...') holds at least one LTR-RT protein domain."""
    if not domains or domains == ".":
        return False
    for tok in domains.split(";"):
        name, _, rest = tok.partition("|")
        group = rest.split("@", 1)[0]
        if name.upper() in LTR_DOMAINS and group not in NON_LTR_DOMAIN_GROUPS:
            return True
    return False


def parse_depth_tsv(lines, depth="."):
    """Depth TSV (calls) -> list of call dicts with genome coordinates."""
    calls = []
    cols = None
    for ln in lines:
        if not ln:
            continue
        f = ln.split("\t")
        if ln.startswith("#") or f[0] == "seq_id":
            if f[0].lstrip("#") == "seq_id":
                cols = {c.lstrip("#"): i for i, c in enumerate(f)}
            continue
        if cols is None:
            die("depth TSV has no header line")
        m = ID_RE.match(f[0])
        if not m:
            log(f"[WARN] skipping row with unparsable id: {f[0][:60]}", always=True)
            continue
        s, e = int(m.group(2)), int(m.group(3))

        def g(c, default=".", cols=cols, f=f):
            i = cols.get(c)
            return f[i] if i is not None and i < len(f) else default

        try:
            ltrs = [(s + int(g("ltr5_start")) - 1, s + int(g("ltr5_end")) - 1),
                    (s + int(g("ltr3_start")) - 1, s + int(g("ltr3_end")) - 1)]
        except ValueError:
            ltrs = []
        try:
            ident = float(g("identity", "nan"))
        except ValueError:
            ident = float("nan")
        cls, sup, clade = parse_label(f[0])
        dom = g("domains")
        calls.append({"id": f[0], "coord": coord_of(f[0]), "seq": m.group(1), "s": s, "e": e, "order": cls, "sf": sup,
                      "clade": clade, "identity": ident,
                      "ltr_len": int(g("ltr5_len", "0")) if g("ltr5_len", "0").isdigit() else 0,
                      "motif": g("motif").lower(), "tsd": g("tsd"), "domains": dom,
                      "dom": int(dom not in (".", "", "NA")), "ltr_dom": int(has_ltr_domain(dom)),
                      "depth": depth, "ltrs": ltrs})
    return calls


def parse_clusters(lines):
    """rep<TAB>member lines -> {member: rep} (first occurrence kept, as flag_fp does)."""
    member2rep = {}
    for ln in lines:
        p = ln.split("\t")
        if len(p) >= 2 and p[1] not in member2rep:
            member2rep[p[1]] = p[0]
    return member2rep


def read_reboundary(run, prefix):
    """<prefix>_reboundary.tsv -> ({old coord: new coord} for moved calls, {old coord: target coord} for
    calls merged into another). Empty when the run has no such table."""
    moved, merged = {}, {}
    name = f"{prefix}_reboundary.tsv"
    if not run.has(name):
        return moved, merged
    col = None
    for ln in run.lines(name):
        f = ln.split("\t")
        if ln.startswith("#"):
            col = {c.lstrip("#"): i for i, c in enumerate(f)}
            continue
        if col is None or len(f) <= col.get("decision", 10 ** 6):
            continue
        dec, old, new = f[col["decision"]], coord_of(f[col["old_seq_id"]]), coord_of(f[col["new_seq_id"]])
        if dec == "moved" and new != ".":
            moved[old] = new
        elif dec == "merged" and new != ".":
            merged[old] = new
    return moved, merged


def attrs(s):
    d = {}
    for kv in s.rstrip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def read_peel_gff(path):
    """LTR_peel final GFF3 -> list of call dicts (domain flag from protein_match children)."""
    calls, by_id = [], {}
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] == "LTR_retrotransposon":
                a = attrs(f[8])
                cl = (a.get("classification", "") + "///").split("/")
                c = {"id": a.get("ID", "."), "coord": f"{f[0]}:{f[3]}-{f[4]}", "seq": f[0], "s": int(f[3]), "e": int(f[4]),
                     "order": cl[0] or "unknown", "sf": cl[1] or "unknown", "clade": cl[2] or "unknown",
                     "dom": 0, "ltr_dom": 0, "ltrs": []}
                by_id[c["id"]] = c
                calls.append(c)
            elif f[2] == "long_terminal_repeat":
                p = attrs(f[8]).get("Parent")
                if p in by_id:
                    by_id[p]["ltrs"].append((int(f[3]), int(f[4])))
            elif f[2] == "protein_match":
                p = attrs(f[8]).get("Parent")
                if p in by_id:
                    by_id[p]["dom"] = 1
    return calls


def read_edta_intact(path):
    """EDTA intact GFF3 -> LTR elements (features whose type ends in LTR_retrotransposon)."""
    els = []
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for ln in fh:
            if ln.startswith("#") or "classification=LTR" not in ln:
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or not f[2].endswith("LTR_retrotransposon"):
                continue
            a = attrs(f[8])
            els.append({"id": a.get("ID", "."), "seq": f[0], "s": int(f[3]), "e": int(f[4]), "name": a.get("Name", "."),
                        "cls": a.get("classification", "NA"), "identity": a.get("ltr_identity", "NA"),
                        "rm2_call": "NA", "rm2_label": "."})
    if not els:
        die(f"no LTR_retrotransposon features with an LTR classification in {path}")
    return els


# ----------------------------------------------------------------------------- family check
def family_metrics(members, internal_map):
    """(dominance, reconstitution) exactly as ltr_peel.flag_fp computes them."""
    n = len(members)
    real = Counter()
    for m in members:
        _, sup, clade = parse_label(m)
        if sup not in IGNORE and clade not in IGNORE:
            real[clade] += 1
    dom = max(real.values()) / n if real else 0.0
    counts = Counter(internal_map.get(m, "__orphan__" + m) for m in members)
    recon = sum(c for c in counts.values() if c >= 2) / n
    return dom, recon


def verdict_current(dominance, recon, max_dominance, max_recon):
    if dominance >= max_dominance:
        return "safe"
    return "recovered" if recon > max_recon else "false_positive"


def member_supports_ltr(member_id, call):
    """Gate (d): the member has an LTR-RT protein domain of its own, or a named LTR superfamily."""
    if call is not None and call["ltr_dom"]:
        return True
    cls, sup, _ = parse_label(member_id)
    return cls == "LTR" and sup not in IGNORE


def verdict_domain_gate(support_share, recon, min_support, max_recon):
    if support_share >= min_support:
        return "safe"
    return "recovered" if recon > max_recon else "false_positive"


# ----------------------------------------------------------------------------- interval helpers
def verdict_rule_f(tsd_share, domain_share, min_tsd, min_domain):
    """Scenario f: false only when both structural signals are weak; clade names and clustering play no part."""
    return "false_positive" if tsd_share < min_tsd and domain_share < min_domain else "kept"


def build_index(items):
    idx = defaultdict(list)
    for i, c in enumerate(items):
        for b in range(c["s"] // BIN, c["e"] // BIN + 1):
            idx[(c["seq"], b)].append(i)
    return idx


def overlapping(idx, items, seq, s, e):
    seen = set()
    for b in range(s // BIN, e // BIN + 1):
        for i in idx.get((seq, b), ()):
            if i not in seen and items[i]["s"] <= e and items[i]["e"] >= s:
                seen.add(i)
    return seen


def match_levels(q, t):
    """(exact, reciprocal80, cov50 of q) for query q against target t."""
    ov = min(q["e"], t["e"]) - max(q["s"], t["s"]) + 1
    if ov <= 0:
        return False, False, False
    fq, ft = ov / (q["e"] - q["s"] + 1), ov / (t["e"] - t["s"] + 1)
    return (abs(q["s"] - t["s"]) <= TOL and abs(q["e"] - t["e"]) <= TOL, fq >= 0.8 and ft >= 0.8, fq >= 0.5)


def edta_matches(edta, calls):
    """Per EDTA element three sets of call indices (exact, reciprocal80, cov50)."""
    idx = build_index(calls)
    out = []
    for q in edta:
        sets = (set(), set(), set())
        for i in overlapping(idx, calls, q["seq"], q["s"], q["e"]):
            for k, hit in enumerate(match_levels(q, calls[i])):
                if hit:
                    sets[k].add(i)
        out.append(sets)
    return out


def read_trf(path):
    """Satellome TRF table -> {seq: (starts, ends)} of merged arrays with unit >= MIN_TR_PERIOD."""
    raw = defaultdict(list)
    with open(path, errors="replace") as fh:
        for ln in fh:
            f = ln.split("\t", 10)
            try:
                s, e, per = int(f[6]), int(f[7]), float(f[8])
            except (ValueError, IndexError):
                continue
            if per >= MIN_TR_PERIOD:
                raw[f[2].rsplit("_", 2)[0]].append((min(s, e), max(s, e)))
    merged = {}
    for seq, iv in raw.items():
        iv.sort()
        ss, ee = [iv[0][0]], [iv[0][1]]
        for a, b in iv[1:]:
            if a <= ee[-1] + 1:
                ee[-1] = max(ee[-1], b)
            else:
                ss.append(a)
                ee.append(b)
        merged[seq] = (ss, ee)
    return merged


def tr_fraction(trf, seq, s, e):
    if seq not in trf:
        return 0.0
    ss, ee = trf[seq]
    i = max(0, bisect.bisect_right(ss, s) - 1)
    cov = 0
    while i < len(ss) and ss[i] <= e:
        cov += max(0, min(e, ee[i]) - max(s, ss[i]) + 1)
        i += 1
    return cov / (e - s + 1)


# ----------------------------------------------------------------------------- RM2 labels of EDTA elements
def rm2_call_from_cov(a, b, c):
    """LTR when LTR-labelled RM2 families cover >= half the element (and at least as much as non-LTR ones)."""
    if a >= 0.5 and a >= b:
        return "LTR"
    if b >= 0.5:
        return "nonLTR"
    if c >= 0.5:
        return "Unknown"
    return "none" if a + b + c < 0.1 else "partial"


def load_rm2_table(path, edta, acc):
    """Per-element label table (columns seq,start,end and rm2_call or cov_LTR/cov_nonLTR/cov_Unknown)."""
    opener = gzip.open if path.endswith(".gz") else open
    key = {(e["seq"], e["s"], e["e"]): e for e in edta}
    n = 0
    with opener(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        col = {c: i for i, c in enumerate(hdr)}
        for need in ("seq", "start", "end"):
            if need not in col:
                die(f"{path}: label table lacks column '{need}'")
        pre = "rm2_" if "rm2_cov_LTR" in col else ""
        if "rm2_call" not in col and pre + "cov_LTR" not in col:
            die(f"{path}: label table needs rm2_call or cov_LTR/cov_nonLTR/cov_Unknown")
        lab_col = next((c for c in ("rm2_best_ltr_label", "best_ltr_label") if c in col), None)
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if acc and "acc" in col and f[col["acc"]] != acc:
                continue
            e = key.get((f[col["seq"]], int(f[col["start"]]), int(f[col["end"]])))
            if e is None:
                continue
            if "rm2_call" in col:
                e["rm2_call"] = f[col["rm2_call"]]
            elif f[col[pre + "cov_LTR"]] != "NA":
                e["rm2_call"] = rm2_call_from_cov(*(float(f[col[pre + k]]) for k in
                                                    ("cov_LTR", "cov_nonLTR", "cov_Unknown")))
            if lab_col:
                e["rm2_label"] = f[col[lab_col]]
            n += 1
    return n


def union_len(iv):
    iv = sorted(iv)
    tot, cs, ce = 0, None, None
    for a, b in iv:
        if cs is None:
            cs, ce = a, b
        elif a <= ce + 1:
            ce = max(ce, b)
        else:
            tot += ce - cs + 1
            cs, ce = a, b
    return tot + (ce - cs + 1 if cs is not None else 0)


def label_with_rm2_library(lib, intact_fa, edta):
    """Label EDTA elements by megablast of the RM2 library against their sequences (>= 80% identity HSPs)."""
    for tool in ("makeblastdb", "blastn"):
        if shutil.which(tool) is None:
            die(f"{tool} not found on PATH (needed when --rm2-labels is an RM2 library)")
    if not os.path.isfile(intact_fa):
        die(f"EDTA intact FASTA not found: {intact_fa} (give --edta-intact-fa)")
    key = {(e["seq"], e["s"], e["e"]): i for i, e in enumerate(edta)}
    with tempfile.TemporaryDirectory() as tmp:
        db, q = os.path.join(tmp, "el.fa"), os.path.join(tmp, "rm2.fa")
        present, keep = set(), False
        with open(intact_fa) as fh, open(db, "w") as fo:
            for ln in fh:
                if ln[0] == ">":
                    keep = False
                    h = ln[1:].strip()
                    if "#LTR" in h and "|" in h:
                        m = re.match(r"^(.+):(\d+)\.\.(\d+)$", h.split("|", 1)[1].split("#")[0])
                        if m:
                            a, b = int(m.group(2)), int(m.group(3))
                            i = key.get((m.group(1), min(a, b), max(a, b)))
                            if i is not None and i not in present:
                                present.add(i)
                                keep = True
                                fo.write(f">e{i}\n")
                elif keep:
                    fo.write(ln)
        labels = {}
        with open(lib) as fh, open(q, "w") as fo:
            for ln in fh:
                if ln[0] == ">":
                    h = ln[1:].split()[0]
                    labels[f"f{len(labels)}"] = h.split("#", 1)[1] if "#" in h else "Unknown"
                    fo.write(f">f{len(labels) - 1}\n")
                else:
                    fo.write(ln)
        if not present:
            die("no EDTA intact LTR element sequence found in the intact FASTA")
        subprocess.run(["makeblastdb", "-in", db, "-dbtype", "nucl", "-out", db], check=True,
                       stdout=subprocess.DEVNULL)
        res = subprocess.run(["blastn", "-task", "megablast", "-query", q, "-db", db, "-evalue", "1e-10",
                              "-num_threads", "1", "-max_target_seqs", "100000", "-max_hsps", "20",
                              "-perc_identity", "80", "-outfmt", "6 qseqid sseqid sstart send"],
                             check=True, capture_output=True, text=True)
    hits = defaultdict(lambda: defaultdict(list))
    for ln in res.stdout.splitlines():
        f = ln.split("\t")
        hits[int(f[1][1:])][labels[f[0]]].append(tuple(sorted((int(f[2]), int(f[3])))))
    for i in present:
        e = edta[i]
        ln_ = e["e"] - e["s"] + 1
        grp, best = defaultdict(list), (0, ".")
        for lab, iv in hits.get(i, {}).items():
            top = lab.split("/")[0]
            g = "LTR" if top == "LTR" else "Unknown" if top.lower() == "unknown" else "nonLTR"
            grp[g].extend(iv)
            if g == "LTR":
                best = max(best, (union_len(iv), lab))
        e["rm2_call"] = rm2_call_from_cov(*(union_len(grp[g]) / ln_ for g in ("LTR", "nonLTR", "Unknown")))
        e["rm2_label"] = best[1]
    return len(present)


# ----------------------------------------------------------------------------- reporting helpers
def pct(a, b):
    return "NA" if not b else f"{100 * a / b:.1f}"


def median(v):
    v = [x for x in v if x == x]
    return statistics.median(v) if v else float("nan")


def recall_counts(match_sets, kept, subset):
    """Number of EDTA elements (indices in subset) recovered at each level by the kept call indices."""
    out = [0, 0, 0]
    for i in subset:
        for k in range(3):
            if match_sets[i][k] & kept:
                out[k] += 1
    return out


def scenario_row(name, desc, calls, kept, match_sets, edta, ltr_subset, trf_frac):
    kept_calls = [calls[i] for i in kept]
    nodom = [i for i in kept if not calls[i]["dom"]]
    all_idx = range(len(edta))
    r_all = recall_counts(match_sets, kept, all_idx)
    r_ltr = recall_counts(match_sets, kept, ltr_subset)
    tand = "NA" if trf_frac is None else pct(sum(trf_frac[i] >= 0.5 for i in nodom), len(nodom))
    return [name, desc, len(kept_calls), sum(c["dom"] for c in kept_calls), len(nodom), tand, len(edta)] + \
           [pct(x, len(edta)) for x in r_all] + [len(ltr_subset)] + [pct(x, len(ltr_subset)) for x in r_ltr]


SCEN_HEADER = ["scenario", "description", "n_calls", "n_calls_domain", "n_calls_nodomain",
               "pct_nodomain_calls_in_tandem_arrays", "n_edta", "recall_exact", "recall_recip80", "recall_cov50",
               "n_edta_rm2_ltr", "recall_exact_rm2ltr", "recall_recip80_rm2ltr", "recall_cov50_rm2ltr"]
FAM_HEADER = ["rep", "n", "dominance", "reconstitution", "verdict", "ltr_support_share", "verdict_domain_gate",
              "verdict_rule_f", "share_own_domain", "superfamily_mix", "median_identity", "median_ltr_len",
              "share_edta_recip80", "share_edta_rm2_ltr", "rm2_label_of_matched", "share_in_trf_arrays",
              "share_tandem_flagged", "share_tsd", "share_tgca", "assessment"]


def assess(dom_share, edta_share, edta_ltr_share, trf_share):
    """real: >= 50% of members with LTR-RT domains, or >= 30% matched by an EDTA intact element RM2 calls LTR.
    false: not real and (>= 50% of members in tandem arrays, or < 10% with domains and < 5% EDTA-matched)."""
    if dom_share >= 0.5 or edta_ltr_share >= 0.3:
        return "looks_real"
    if (trf_share is not None and trf_share >= 0.5) or (dom_share < 0.1 and edta_share < 0.05):
        return "looks_false"
    return "unclear"


def print_table(header, rows, out=sys.stdout):
    w = [max(len(str(x)) for x in col) for col in zip(header, *rows)] if rows else [len(h) for h in header]
    for r in [header] + rows:
        print("  ".join(str(x).ljust(w[i]) for i, x in enumerate(r)).rstrip(), file=out)


# ----------------------------------------------------------------------------- main
def evaluate(args):
    P = args.prefix
    run = RunTables(args.run_dir, P)
    names = run.names()
    pre_names = sorted(n for n in names if re.fullmatch(re.escape(P) + r"_depth\d+_ltr\.tsv", n))
    clean_names = sorted(n for n in names if re.fullmatch(re.escape(P) + r"_depth\d+_clean_ltr\.tsv", n))
    if not pre_names:
        die(f"no {P}_depth<N>_ltr.tsv (calls before the family check) in {args.run_dir} or its tar; "
            f"was the run made with --keep-intermediates, and is --prefix right?")
    calls = []
    for n in pre_names:
        calls += parse_depth_tsv(run.lines(n, prefer_tar=True), depth=re.search(r"_depth(\d+)_", n).group(1))
    by_coord = {c["coord"]: i for i, c in enumerate(calls)}
    if len(by_coord) != len(calls):
        log(f"[WARN] {len(calls) - len(by_coord)} calls share coordinates with another call", always=True)
    log(f"[INFO] {len(calls)} calls before the family check, from {len(pre_names)} depth table(s)", always=True)
    # The boundary refinement runs after the check and rewrites only the final tables. Carry its moves over
    # to the pre-check calls so every scenario is measured on the same coordinates; cluster and tandem
    # tables keep the pre-check names (c["coord"]), matching uses the refined span (c["s"], c["e"]).
    moved, merged = read_reboundary(run, P)
    for old, new in moved.items():
        i, m = by_coord.get(old), ID_RE.match(new)
        if i is not None and m:
            calls[i].update(seq=m.group(1), s=int(m.group(2)), e=int(m.group(3)), fcoord=new)
    final_of = {c.get("fcoord", c["coord"]): i for i, c in enumerate(calls)}
    merged_idx = {}
    for old, into in merged.items():
        i, j = by_coord.get(old), final_of.get(into, by_coord.get(into))
        if i is not None and j is not None and i != j:
            merged_idx[i] = j
    if moved or merged:
        log(f"[INFO] boundary refinement after the check: {len(moved)} moved, {len(merged)} merged away",
            always=True)

    # ---- family check, recomputed from the cluster tables
    cons_name = run.find(re.escape(P) + r"_all_ltr\.consensus_id[\d.]+_cluster\.tsv$")
    int_name = run.find(re.escape(P) + r"_all_ltr\.internal_id[\d.]+_cluster\.tsv$")
    if not cons_name or not int_name:
        die(f"consensus/internal cluster tables of {P} not found in {args.run_dir} or its tar")
    member2rep = parse_clusters(run.lines(cons_name))
    internal = parse_clusters(run.lines(int_name))
    if not member2rep:
        die("consensus cluster table is empty")
    fams = defaultdict(list)
    for mem, rep in member2rep.items():
        fams[rep].append(mem)
    judged = {rep: mem for rep, mem in fams.items() if len(mem) >= args.min_members}
    absent = sum(1 for m in member2rep if coord_of(m) not in by_coord)
    if absent:
        log(f"[WARN] {absent}/{len(member2rep)} cluster members are not in the depth tables", always=True)
    tandem = set()
    tname = f"{P}_fpcheck.tandem.tsv"
    if run.has(tname):
        for ln in run.lines(tname):
            f = ln.split("\t")
            if not ln.startswith("#") and len(f) >= 4 and f[3] == "tandem":
                tandem.add(coord_of(f[0]))
    else:
        log(f"[WARN] {tname} not found; no call is treated as tandem-flagged", always=True)
    scored = {}
    sname = f"{P}_fpcheck.family_scores.tsv"
    if run.has(sname):
        rows = [ln.split("\t") for ln in run.lines(sname) if ln]
        col = {c: i for i, c in enumerate(rows[0])} if rows else {}
        for f in rows[1:]:
            scored[f[col["rep"]]] = f[col["verdict"]]

    # ---- references
    edta = read_edta_intact(args.edta_intact)
    acc = args.acc or (P[:-5] if P.endswith("_LTRs") else "")
    if args.rm2_labels:
        with (gzip.open if args.rm2_labels.endswith(".gz") else open)(args.rm2_labels, "rt") as fh:
            is_fasta = fh.read(1) == ">"
        if is_fasta:
            fa = args.edta_intact_fa or re.sub(r"\.gff3(\.gz)?$", ".fa", args.edta_intact)
            n = label_with_rm2_library(args.rm2_labels, fa, edta)
        else:
            n = load_rm2_table(args.rm2_labels, edta, acc)
        log(f"[INFO] RM2 labels for {n}/{len(edta)} EDTA intact elements", always=True)
        if n == 0:
            die("no EDTA element found in --rm2-labels (wrong genome, or --acc needed?)")
    ltr_subset = [i for i, e in enumerate(edta) if e["rm2_call"] == "LTR"]
    trf = read_trf(args.trf) if args.trf else None
    trf_frac = [tr_fraction(trf, c["seq"], c["s"], c["e"]) for c in calls] if trf else None
    log(f"[INFO] {len(edta)} EDTA intact LTR elements, {len(ltr_subset)} that RM2 labels LTR", always=True)

    match_sets = edta_matches(edta, calls)
    # per call: matched by an EDTA intact element at reciprocal 80% (and that element's RM2 call/label)
    call_edta = {}
    for ei, sets in enumerate(match_sets):
        for ci in sets[1]:
            if ci not in call_edta or edta[ei]["rm2_call"] == "LTR":
                call_edta[ci] = ei

    # ---- 1. family table
    fam_rows, fp_cur, fp_dom, fp_f, n_mismatch = [], set(), set(), set(), 0
    for rep, members in judged.items():
        n = len(members)
        dom, recon = family_metrics(members, internal)
        v_cur = verdict_current(dom, recon, args.max_dominance, args.max_recon)
        if rep in scored and scored[rep] != v_cur:
            n_mismatch += 1
            log(f"[WARN] verdict differs from family_scores.tsv for {rep}: {scored[rep]} vs {v_cur}; "
                f"using the file's verdict", always=True)
            v_cur = scored[rep]
        idx = [by_coord.get(coord_of(m)) for m in members]
        mc = [calls[i] if i is not None else None for i in idx]
        support = sum(member_supports_ltr(m, c) for m, c in zip(members, mc)) / n
        v_dom = verdict_domain_gate(support, recon, args.domain_gate, args.max_recon)
        if v_cur == "false_positive":
            fp_cur.update(coord_of(m) for m in members)
        if v_dom == "false_positive":
            fp_dom.update(coord_of(m) for m in members)
        have = [c for c in mc if c is not None]
        own = sum(c["ltr_dom"] for c in have) / n
        tsd_share = sum(c["tsd"] not in (".", "NA", "") for c in have) / n
        v_f = verdict_rule_f(tsd_share, own, args.f_min_tsd, args.f_min_domain)
        if v_f == "false_positive":
            fp_f.update(coord_of(m) for m in members)
        matched = [call_edta[i] for i in idx if i is not None and i in call_edta]
        m_ltr = [e for e in matched if edta[e]["rm2_call"] == "LTR"]
        labs = Counter(edta[e]["rm2_label"] if edta[e]["rm2_call"] == "LTR" else "rm2:" + edta[e]["rm2_call"]
                       for e in matched)
        trf_share = None if trf_frac is None else sum(trf_frac[i] >= 0.5 for i in idx if i is not None) / n
        sfmix = Counter(parse_label(m)[1] for m in members)
        fam_rows.append([
            rep, n, f"{dom:.3f}", f"{recon:.3f}", v_cur, f"{support:.3f}", v_dom, v_f, f"{own:.3f}",
            ";".join(f"{k}:{v}" for k, v in sfmix.most_common(4)),
            f"{median([c['identity'] for c in have]):.3f}", f"{median([c['ltr_len'] for c in have]):.0f}",
            f"{len(matched) / n:.3f}", f"{len(m_ltr) / n:.3f}",
            ";".join(f"{k}:{v}" for k, v in labs.most_common(3)) or ".",
            "NA" if trf_share is None else f"{trf_share:.3f}",
            f"{sum(coord_of(m) in tandem for m in members) / n:.3f}",
            f"{tsd_share:.3f}",
            f"{sum(c['motif'].startswith('tg') and c['motif'].endswith('ca') for c in have) / n:.3f}",
            assess(own, len(matched) / n, len(m_ltr) / n, trf_share)])
    rank = {"false_positive": 0, "recovered": 1, "safe": 2}
    fam_rows.sort(key=lambda r: (rank.get(r[4], 3), -r[1]))
    if scored and set(scored) != set(judged):
        log(f"[WARN] judged families differ from family_scores.tsv: {len(judged)} recomputed, "
            f"{len(scored)} in the file", always=True)
    log(f"[INFO] {len(fams)} families, {len(judged)} judged (>= {args.min_members} members); verdicts "
        f"{dict(Counter(r[4] for r in fam_rows))}; {n_mismatch} differ from family_scores.tsv", always=True)

    # ---- 2. scenarios, by set arithmetic on the pre-check calls
    all_idx = set(range(len(calls)))
    def idx_of(coords):
        return {by_coord[c] for c in coords if c in by_coord}
    t_idx, fpc_idx, fpd_idx, fpf_idx = idx_of(tandem), idx_of(fp_cur), idx_of(fp_dom), idx_of(fp_f)

    def kept_after(removed):
        """Calls left after a removal; a duplicate call is merged away when its target survives."""
        k = all_idx - removed
        return {i for i in k if merged_idx.get(i) not in k}

    b_calc = kept_after(fpc_idx | t_idx)
    scen = []
    if args.batch_gff:
        bcalls = read_peel_gff(args.batch_gff)
        bm = edta_matches(edta, bcalls)
        btrf = [tr_fraction(trf, c["seq"], c["s"], c["e"]) for c in bcalls] if trf else None
        scen.append(scenario_row("a", "batch final (mask + re-detection where triggered)", bcalls,
                                 set(range(len(bcalls))), bm, edta, ltr_subset, btrf))
    else:
        bm = None
    if clean_names:
        clean = set()
        for n in clean_names:
            clean.update(c["coord"] for c in parse_depth_tsv(run.lines(n)))
        b_idx = {final_of[c] for c in clean if c in final_of}
        extra = len(clean) - len(b_idx)
        log(f"[CHECK] run final: {len(clean)} calls; recomputed (c minus flagged families minus tandem): "
            f"{len(b_calc)}; in both {len(b_idx & b_calc)}; final calls absent from the pre-check tables: {extra}",
            always=True)
    else:
        log("[WARN] no *_clean_ltr.tsv found; scenario b is the recomputed set", always=True)
        b_idx = b_calc
    scen.append(scenario_row("b", "one attempt, flagged families + tandem removed (run final)", calls, b_idx,
                             match_sets, edta, ltr_subset, trf_frac))
    keep = {"b": b_idx, "c": kept_after(set()), "d": kept_after(fpd_idx | t_idx), "e": kept_after(t_idx),
            "f": kept_after(fpf_idx | t_idx)}
    scen.append(scenario_row("c", "one attempt, nothing removed", calls, keep["c"], match_sets, edta, ltr_subset,
                             trf_frac))
    scen.append(scenario_row("d", "one attempt, domain-based first gate, tandem removed", calls, keep["d"],
                             match_sets, edta, ltr_subset, trf_frac))
    scen.append(scenario_row("e", "one attempt, only tandem-flagged removed", calls, keep["e"], match_sets,
                             edta, ltr_subset, trf_frac))
    scen.append(scenario_row("f", f"one attempt, family false only if TSD share < {args.f_min_tsd:g} and "
                                  f"own-domain share < {args.f_min_domain:g}, tandem removed", calls, keep["f"],
                             match_sets, edta, ltr_subset, trf_frac))

    # ---- 3. FP fraction (flagged elements / all consensus-cluster members), as flag_fp defines it
    n_all = len(member2rep)
    n_cur = sum(r[1] for r in fam_rows if r[4] == "false_positive")
    n_dom = sum(r[1] for r in fam_rows if r[6] == "false_positive")
    i_f = FAM_HEADER.index("verdict_rule_f")
    n_f = sum(r[1] for r in fam_rows if r[i_f] == "false_positive")
    fp_rows = [["current", sum(r[4] == "false_positive" for r in fam_rows), n_cur, n_all, f"{n_cur / n_all:.4f}",
                "yes" if n_cur / n_all > args.mask_threshold else "no"],
               ["domain_gate(d)", sum(r[6] == "false_positive" for r in fam_rows), n_dom, n_all,
                f"{n_dom / n_all:.4f}", "yes" if n_dom / n_all > args.mask_threshold else "no"],
               ["structural_rule(f)", sum(r[i_f] == "false_positive" for r in fam_rows), n_f, n_all,
                f"{n_f / n_all:.4f}", "yes" if n_f / n_all > args.mask_threshold else "no"]]
    fp_header = ["gate", "flagged_families", "flagged_elements", "all_elements", "fp_fraction",
                 f"mask_would_trigger(>{args.mask_threshold:g})"]

    # ---- write
    out = args.out_prefix
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    for path, header, rows in ((out + ".families.tsv", FAM_HEADER, fam_rows),
                               (out + ".scenarios.tsv", SCEN_HEADER, scen),
                               (out + ".fp_fraction.tsv", fp_header, fp_rows)):
        with open(path, "w") as fh:
            fh.write("\t".join(header) + "\n")
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")
    with gzip.open(out + ".edta_elements.tsv.gz", "wt") as fh:
        fh.write("seq\tstart\tend\tedta_class\tltr_identity\trm2_call\trm2_label" +
                 ("\ta_cov50" if bm else "") + "".join(f"\t{k}_cov50" for k in keep) + "\tlost_to\n")
        for i, e in enumerate(edta):
            flags = [int(bool(match_sets[i][2] & keep[k])) for k in keep]
            # which removal loses an element that the pre-check calls had
            lost = "."
            if flags[1] and not flags[0]:
                gone = match_sets[i][2] - keep["b"]
                lost = "family_purge" if gone & fpc_idx else "tandem_flag" if gone & t_idx else "other"
            a = [str(int(bool(bm[i][2])))] if bm else []
            fh.write("\t".join([e["seq"], str(e["s"]), str(e["e"]), e["cls"], e["identity"], e["rm2_call"],
                                e["rm2_label"]] + a + [str(x) for x in flags] + [lost]) + "\n")

    # ---- print
    print(f"# purge_eval  run={args.run_dir}  prefix={P}")
    print("\n## Scenarios (recall of EDTA intact LTR elements, %)")
    print_table([h.replace("recall_", "").replace("pct_nodomain_calls_in_tandem_arrays", "nodom_tandem%")
                 for h in SCEN_HEADER[:1] + SCEN_HEADER[2:]], [r[:1] + r[2:] for r in scen])
    print("\n## FP fraction and masking trigger")
    print_table(fp_header, fp_rows)
    print(f"\n## Current verdict against rule f (false when TSD share < {args.f_min_tsd:g} and own-domain share "
          f"< {args.f_min_domain:g}): families / members")
    cross = Counter()
    for r in fam_rows:
        cross[(r[4], r[i_f], "fam")] += 1
        cross[(r[4], r[i_f], "mem")] += r[1]
    print_table(["current", "kept_by_f", "false_by_f"],
                [[v] + [f"{cross[(v, w, 'fam')]} / {cross[(v, w, 'mem')]}" for w in ("kept", "false_positive")]
                 for v in sorted({r[4] for r in fam_rows}, key=lambda x: rank.get(x, 3))])
    purged = [r for r in fam_rows if r[4] == "false_positive"]
    print(f"\n## Purged families, {min(args.top, len(purged))} largest of {len(purged)} "
          f"({dict(Counter(r[-1] for r in purged))})")
    short = ["rep", "n", "dom", "recon", "ltr_support", "gate_d", "rule_f", "own_dom", "superfamilies", "id", "ltr_len",
             "edta80", "edta_rm2ltr", "rm2_label", "trf", "tand_flag", "tsd", "tgca", "assessment"]
    print_table(short, [[coord_of(r[0])] + r[1:4] + r[5:] for r in purged[:args.top]])
    log(f"[INFO] wrote {out}.families.tsv, .scenarios.tsv, .fp_fraction.tsv, .edta_elements.tsv.gz", always=True)
    return fam_rows, scen, fp_rows


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True, help="test run folder (final tables and intermediates.tar.gz)")
    ap.add_argument("--prefix", required=True, help="LTR_peel output prefix, e.g. GCA_918807975.1_LTRs")
    ap.add_argument("--edta-intact", required=True, help="EDTA intact GFF3 of the same assembly")
    ap.add_argument("--out-prefix", required=True, help="prefix of the output tables")
    ap.add_argument("--batch-gff", help="final GFF3 of the batch run of the same genome (scenario a)")
    ap.add_argument("--rm2-labels", help="per-EDTA-element RM2 label table (seq,start,end + rm2_call or cov_*), "
                                         "or the RM2 library FASTA (then elements are labelled with blastn)")
    ap.add_argument("--edta-intact-fa", help="EDTA intact FASTA, only for the RM2-library mode "
                                             "(default: --edta-intact with .gff3 replaced by .fa)")
    ap.add_argument("--trf", help="satellome TRF table; arrays with unit >= 50 bp give the tandem shares")
    ap.add_argument("--acc", help="accession to select in a multi-genome label table (default: from --prefix)")
    ap.add_argument("--min-members", type=int, default=10, help="family size the check judges (default 10)")
    ap.add_argument("--max-dominance", type=float, default=0.51, help="current first gate (default 0.51)")
    ap.add_argument("--max-recon", type=float, default=0.51, help="second gate, reconstitution (default 0.51)")
    ap.add_argument("--domain-gate", type=float, default=0.51,
                    help="scenario d: share of members with an LTR-RT domain or named superfamily (default 0.51)")
    ap.add_argument("--f-min-tsd", type=float, default=0.3,
                    help="scenario f: TSD share below which a family can be false (default 0.3); a family is "
                         "false only when it is also below --f-min-domain")
    ap.add_argument("--f-min-domain", type=float, default=0.3,
                    help="scenario f: share of members with their own LTR-RT protein domain below which a "
                         "family can be false (default 0.3)")
    ap.add_argument("--mask-threshold", type=float, default=0.10, help="FP fraction that triggers masking")
    ap.add_argument("--top", type=int, default=15, help="purged families to print (default 15)")
    ap.add_argument("-v", "--verbose", action="store_true", help="per-step progress")
    return ap.parse_args(argv)


def main(argv=None):
    global VERBOSE
    args = parse_args(argv)
    VERBOSE = args.verbose
    for p in (args.edta_intact, args.batch_gff, args.rm2_labels, args.trf):
        if p and not os.path.isfile(p):
            die(f"no such file: {p}")
    evaluate(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
