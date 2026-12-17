#!/usr/bin/env python3
"""Cross final LTR_peel calls by the evidence that admitted them with what RepeatMasker says their two LTRs are.

Inputs are the candidate table from fate.py (--candidates-out) and the per-call table from score_refs.py
(--per-call-out, run with --rm-out). Rows are joined on the final call coordinates. Prints one tidy TSV to stdout:
evidence, n_calls, then the percent of those calls in each RepeatMasker category of the LTR pair.
"""

import argparse
import collections
import csv
import gzip
import sys


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def category(left, right, same_family):
    if left == "LTR" and right == "LTR":
        return "both_LTR"
    if left == "LINE" and right == "LINE":
        return "both_LINE"
    if "LINE" in (left, right):
        return "one_LINE"
    if left == right == "none":
        return "unannotated"
    if left == right and same_family == "1":
        return "same_other_family"
    if left == right:
        return "both_" + left.split("/")[0]
    if "LTR" in (left, right):
        return "one_LTR"
    return "mixed_other"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("candidates", help="fate.py --candidates-out table (optionally .gz)")
    ap.add_argument("percall", help="score_refs.py --per-call-out table")
    ap.add_argument("--label", default=".", help="value for the first output column")
    a = ap.parse_args()
    # fate.py names a final call seqid:start-end (the GFF3 Name); score_refs.py gives the same coordinates
    pc = {f'{r["seqid"]}:{r["start"]}-{r["end"]}': r for r in csv.DictReader(opn(a.percall), delimiter="\t")}
    tab = collections.defaultdict(collections.Counter)
    nomatch = 0
    for r in csv.DictReader(opn(a.candidates), delimiter="\t"):
        if r["fate"] != "final":
            continue
        p = pc.get(r["final_id"])
        if p is None:
            nomatch += 1
            continue
        ev = r["evidence"]
        ev = {"hmm+tsd": "hmm", "tsd+pass2": "tsd"}.get(ev, ev)  # hmm = passed the classifier's own thresholds
        c = category(p["ltrL_rm_broad"], p["ltrR_rm_broad"], p.get("same_family_both", "0"))
        tab[ev][c] += 1
        tab["ALL"][c] += 1
    cats = [
        "both_LTR",
        "one_LTR",
        "unannotated",
        "both_LINE",
        "one_LINE",
        "both_SINE",
        "both_DNA",
        "both_Satellite",
        "both_Unknown",
        "same_other_family",
        "mixed_other",
    ]
    extra = sorted({c for t in tab.values() for c in t} - set(cats))
    cats += extra
    print("\t".join(["label", "evidence", "n_calls"] + [c + "_pct" for c in cats]))
    for ev in ["hmm", "pass2", "tsd", "weak_hmm", "ALL"] + sorted(
        set(tab) - {"hmm", "pass2", "tsd", "weak_hmm", "ALL"}
    ):
        if ev not in tab:
            continue
        n = sum(tab[ev].values())
        print("\t".join([a.label, ev, str(n)] + [f"{100 * tab[ev][c] / n:.1f}" for c in cats]))
    if nomatch:
        print(f"[evidence_rm] {nomatch} final candidates had no per-call row", file=sys.stderr)


if __name__ == "__main__":
    main()
