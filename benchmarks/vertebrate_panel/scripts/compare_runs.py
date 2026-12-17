#!/usr/bin/env python3
"""Compare finished test runs of one genome side by side (after report_run.sh made results/ACC.VARIANT/).

Prints, per variant: wall time, caller timeouts, calls, calls by admitting evidence with the share whose two LTRs
RepeatMasker labels LTR-class, recall of the strict reference elements overall and by LTR divergence bin, and the
share of references with no caller candidate. Then, against the first variant, calls lost and gained (reciprocal
overlap >= 0.8) by evidence and RepeatMasker label.
"""

import argparse
import collections
import csv
import gzip
import os
import re

# Folder that holds out/, results/ and refs/. Set PANEL_DIR, or keep them beside this scripts/ folder.
T = os.environ.get("PANEL_DIR") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def rows(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def load(acc, var, tag):
    r = f"{T}/results/{acc}.{var}" + (f".{tag}" if tag else "")
    o = f"{T}/out/{acc}.{var}"
    d = {"var": var}
    st = open(f"{o}/run_stats.txt").read()
    d["wall"] = re.search(r"Elapsed.*?: (\S+)", st).group(1)
    d["threads"] = re.search(r"threads=(\d+)", st).group(1)
    log = open(f"{o}/ltr_peel.log", errors="replace").read()
    d["timeouts"] = sum(
        int(a) + int(b) for a, b in re.findall(r"cut short: LTRharvest on (\d+) chunk\(s\), LTR_FINDER on (\d+)", log)
    )
    m = re.findall(r"TRF long-period pre-mask.*?: (\d+) TRF row\(s\) in (\d+) array\(s\), ([\d,]+) bp", log)
    d["trf_long_bp"] = sum(int(x[2].replace(",", "")) for x in m[:1]) if m else 0
    d["cand_r1"] = (
        re.search(r"candidates per caller: (LTRharvest \d+, LTR_FINDER \d+, FastLTR \d+; merged \d+)", log)
        or [None, "?"]
    )[1]
    pc = {f'{x["seqid"]}:{x["start"]}-{x["end"]}': x for x in rows(f"{r}/percall.tsv.gz")}
    calls = []
    for x in rows(f"{r}/cands.tsv.gz"):
        if x["fate"] != "final":
            continue
        p = pc.get(x["final_id"])
        if p is None:
            continue
        ev = {"hmm+tsd": "hmm", "tsd+pass2": "tsd"}.get(x["evidence"], x["evidence"])
        L, R = p["ltrL_rm_broad"], p["ltrR_rm_broad"]
        lab = "LTR" if L == R == "LTR" else "LINE" if "LINE" in (L, R) else "none" if L == R == "none" else "other"
        calls.append((p["seqid"], int(p["start"]), int(p["end"]), ev, lab))
    d["calls"] = calls
    fate = list(rows(f"{r}/fate.tsv"))
    d["fate"] = fate
    return d


def dbin(v):
    v = float(v)
    return "0-5" if v < 5 else "5-10" if v < 10 else "10-15" if v < 15 else "15-20" if v < 20 else "20+"


def index(calls):
    ix = collections.defaultdict(list)
    for c in calls:
        ix[c[0]].append(c)
    for v in ix.values():
        v.sort(key=lambda c: c[1])
    return ix


def matched(c, ix):
    for o in ix.get(c[0], ()):
        if o[1] > c[2]:
            break
        ov = min(c[2], o[2]) - max(c[1], o[1]) + 1
        if ov > 0 and ov >= 0.8 * (c[2] - c[1] + 1) and ov >= 0.8 * (o[2] - o[1] + 1):
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("acc")
    ap.add_argument("variants", nargs="+", help="first one is the baseline")
    ap.add_argument("--tag", default="", help="reference tag used by report_run.sh (e.g. curated)")
    a = ap.parse_args()
    D = [load(a.acc, v, a.tag) for v in a.variants]
    bins = ["0-5", "5-10", "10-15", "15-20", "20+"]
    print(f"# {a.acc}{' ' + a.tag if a.tag else ''}")
    print(
        "variant\twall\tthreads\ttimeouts\ttrf_long_bp\tcalls\t"
        + "\t".join(f"{e}(n,%LTR,%LINE)" for e in ["hmm", "pass2", "tsd", "weak_hmm"])
    )
    for d in D:
        cells = []
        for e in ["hmm", "pass2", "tsd", "weak_hmm"]:
            s = [c for c in d["calls"] if c[3] == e]
            n = len(s) or 1
            cells.append(
                f"{len(s)},{100 * sum(c[4] == 'LTR' for c in s) / n:.0f},{100 * sum(c[4] == 'LINE' for c in s) / n:.0f}"
            )
        print(
            "\t".join(
                [d["var"], d["wall"], d["threads"], str(d["timeouts"]), str(d["trf_long_bp"]), str(len(d["calls"]))]
                + cells
            )
        )
    print(
        "\nvariant\trefs\trecall%\t"
        + "\t".join(f"recall {b}" for b in bins)
        + "\t"
        + "\t".join(f"no_cand {b}" for b in bins)
        + "\tunclassified%\tfp_family%\tcandidates round 1"
    )
    for d in D:
        F = d["fate"]
        n = len(F)
        rec = [
            100
            * sum(f["last_stage"] == "9" for f in F if dbin(f["div_mean"]) == b)
            / max(1, sum(dbin(f["div_mean"]) == b for f in F))
            for b in bins
        ]
        noc = [
            100
            * sum(f["last_stage"] == "0" for f in F if dbin(f["div_mean"]) == b)
            / max(1, sum(dbin(f["div_mean"]) == b for f in F))
            for b in bins
        ]
        print(
            "\t".join(
                [d["var"], str(n), f"{100 * sum(f['last_stage'] == '9' for f in F) / n:.1f}"]
                + [f"{x:.0f}" for x in rec]
                + [f"{x:.0f}" for x in noc]
                + [
                    f"{100 * sum(f['loss_reason'] == 'unclassified' for f in F) / n:.1f}",
                    f"{100 * sum(f['loss_reason'] == 'fp_family' for f in F) / n:.1f}",
                    d["cand_r1"],
                ]
            )
        )
    base = D[0]
    bix = index(base["calls"])
    for d in D[1:]:
        dix = index(d["calls"])
        lost = collections.Counter((c[3], c[4]) for c in base["calls"] if not matched(c, dix))
        gain = collections.Counter((c[3], c[4]) for c in d["calls"] if not matched(c, bix))
        print(
            f"\n{d['var']} vs {base['var']}: lost {sum(lost.values())}, gained {sum(gain.values())} calls (evidence, RM label of LTRs: lost / gained)"
        )
        for k in sorted(set(lost) | set(gain)):
            print(f"  {k[0]}\t{k[1]}\t{lost[k]}\t{gain[k]}")


if __name__ == "__main__":
    main()
